#include "mechanics_adapter.h"

#include <common/generic_agent_solver.h>
#include <physicell/environment.h>
#include <physicell/solver_registry.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "../../core/PhysiCell_main_mechanics_environment.h"

namespace PhysiCell {

using physicore::index_t;
using physicore::sindex_t;
using physicore::mechanics::physicell::mechanical_agent_data;

namespace {

// PhysiCore looks for neighbors only in the adjacent voxels of its own grid, which has this voxel size.
constexpr double physicore_voxel_size = 30;

bool uses_standard_velocity(const Cell& cell)
{
	return !cell.is_out_of_domain && cell.functions.update_velocity == standard_update_cell_velocity;
}

void load_cell(Cell& cell, index_t i, mechanical_agent_data& data, const physicore::cartesian_mesh& mesh)
{
	const index_t dims = data.base_data.dims;
	const auto position = cell.position();
	for (index_t d = 0; d < dims; ++d)
	{
		// PhysiCore ignores agents with positions outside of the domain.
		data.base_data.positions[i * dims + d] =
			cell.is_out_of_domain ? static_cast<double>(mesh.bounding_box_mins[d]) - 1 : position[d];
		data.velocity[i * dims + d] = 0;
	}

	// PhysiCore finds neighbors only for movable agents, but PhysiCell needs them for all cells.
	data.state_data.is_movable[i] = uses_standard_velocity(cell);
	data.state_data.agent_type_index[i] = find_cell_definition_index(cell.type);
	data.radius[i] = cell.phenotype.geometry.radius;

	const Mechanics& mechanics = cell.phenotype.mechanics;
	data.mechanics_data.cell_cell_adhesion_strength[i] = mechanics.cell_cell_adhesion_strength;
	data.mechanics_data.cell_cell_repulsion_strength[i] = mechanics.cell_cell_repulsion_strength;
	data.mechanics_data.relative_maximum_adhesion_distance[i] = mechanics.relative_maximum_adhesion_distance;
	std::copy_n(mechanics.cell_adhesion_affinities.begin(),
				std::min<std::size_t>(mechanics.cell_adhesion_affinities.size(), data.agent_types_count),
				data.mechanics_data.cell_adhesion_affinities.begin() + i * data.agent_types_count);
}

// Same as in Cell::add_potentials(). The pressure from PhysiCore is not usable: it counts each pair twice, and
// threads update it without synchronization.
double simple_pressure(index_t i, const mechanical_agent_data& data)
{
	constexpr double scale = 0.027288820670331;
	const index_t dims = data.base_data.dims;
	const double* positions = data.base_data.positions.data();

	double pressure = 0;
	for (const index_t neighbor : data.state_data.neighbors[i])
	{
		double distance = 0;
		for (index_t d = 0; d < dims; ++d)
		{
			const double difference = positions[i * dims + d] - positions[neighbor * dims + d];
			distance += difference * difference;
		}
		distance = std::max(std::sqrt(distance), 0.00001);

		const double overlap = 1 - distance / (data.radius[i] + data.radius[neighbor]);
		if (overlap > 0)
			pressure += overlap * overlap / scale;
	}
	return pressure;
}

// The rest of standard_update_cell_velocity(), with the forces between cells taken from PhysiCore
void store_cell(Cell& cell, index_t i, const mechanical_agent_data& data, const std::vector<Cell*>& cells, double dt)
{
	if (cell.functions.add_cell_basement_membrane_interactions)
		cell.functions.add_cell_basement_membrane_interactions(&cell, cell.phenotype, dt);

	cell.state.simple_pressure = simple_pressure(i, data);

	cell.state.neighbors.clear();
	for (const index_t neighbor : data.state_data.neighbors[i])
		cell.state.neighbors.push_back(cells[neighbor]);

	if (cell.is_movable)
	{
		const index_t dims = data.base_data.dims;
		for (index_t d = 0; d < dims; ++d)
			cell.velocity[d] += data.velocity[i * dims + d];
	}

	cell.update_motility_vector(dt);
	cell.velocity += cell.phenotype.motility.motility_vector;
}

// Cells own their data, so it is copied to PhysiCore and back in each step. PhysiCore agents are only a
// buffer: agent i holds the data of (*all_cells)[i] during compute_velocities().
class physicore_mechanics_adapter
	: public MainMechanicsEnvironment,
	  private physicore::generic_agent_solver<physicore::mechanics::physicell::mechanical_agent>
{
	physicore::cartesian_mesh mesh_;

	// Created in the first step, because it needs the number of cell definitions.
	std::unique_ptr<physicore::mechanics::physicell::environment> environment_;

	// Make the PhysiCore environment match the current number of cells and cell definitions.
	void prepare_environment(index_t cells_count, index_t cell_definitions_count);

public:
	void initialize(const BioFVM::Cartesian_Mesh& mechanics_mesh) override;
	void compute_velocities(double dt) override;
};

void physicore_mechanics_adapter::initialize(const BioFVM::Cartesian_Mesh& mechanics_mesh)
{
	if (std::max({ mechanics_mesh.dx, mechanics_mesh.dy, mechanics_mesh.dz }) > physicore_voxel_size)
		throw std::invalid_argument("The PhysiCore mechanics does not support mechanics voxels larger than 30 microns");

	const auto& box = mechanics_mesh.bounding_box;
	const auto lower = [&](int d) { return static_cast<sindex_t>(std::floor(box[d])); };
	const auto upper = [&](int d) { return static_cast<sindex_t>(std::ceil(box[3 + d])); };
	const auto voxel_size = static_cast<index_t>(physicore_voxel_size);

	mesh_ = physicore::cartesian_mesh(BioFVM::microenvironment_i()->simulate_2D() ? 2 : 3,
									  { lower(0), lower(1), lower(2) }, { upper(0), upper(1), upper(2) },
									  { voxel_size, voxel_size, voxel_size });
	environment_.reset();
}

void physicore_mechanics_adapter::prepare_environment(index_t cells_count, index_t cell_definitions_count)
{
	namespace mechanics = physicore::mechanics::physicell;

	if (!environment_ || environment_->agent_types_count != cell_definitions_count)
	{
		environment_ = std::make_unique<mechanics::environment>(mesh_, cell_definitions_count, 0, mechanics_dt);
		environment_->virtual_wall_at_domain_edges = false;
		environment_->solver = mechanics::solver_registry::instance().get("openmp_solver");
		environment_->solver->initialize(*environment_);
	}

	auto& agents = *environment_->agents;
	while (agents.size() < cells_count)
		agents.create();
	while (agents.size() > cells_count)
		agents.remove_at(agents.size() - 1);
}

void physicore_mechanics_adapter::compute_velocities(double dt)
{
	const std::vector<Cell*>& cells = *all_cells;
	const auto cells_count = static_cast<long long>(cells.size());

	prepare_environment(cells.size(), cell_definitions_by_index.size());
	auto& data = retrieve_agent_data(*environment_->agents);

	// PhysiCore ignores cells beyond the adhesion distance, so it would miss the repulsion of overlapping cells.
	bool is_supported = true;
#pragma omp parallel for reduction(&& : is_supported)
	for (long long i = 0; i < cells_count; ++i)
	{
		load_cell(*cells[i], i, data, mesh_);
		is_supported = is_supported
					   && (!uses_standard_velocity(*cells[i])
						   || cells[i]->phenotype.mechanics.relative_maximum_adhesion_distance >= 1);
	}
	if (!is_supported)
		throw std::runtime_error("The PhysiCore mechanics requires a relative maximum adhesion distance of at least 1");

#pragma omp parallel
	{
		// PhysiCore shares the work among the threads of the enclosing parallel region.
		environment_->compute_velocities();

#pragma omp for
		for (long long i = 0; i < cells_count; ++i)
		{
			Cell& cell = *cells[i];
			if (uses_standard_velocity(cell))
				store_cell(cell, i, data, cells, dt);
			else if (cell.functions.update_velocity && !cell.is_out_of_domain)
				cell.functions.update_velocity(&cell, cell.phenotype, dt);
		}
	}
}

} // namespace

std::unique_ptr<Mechanics_Environment_Interface> create_physicore_mechanics()
{
	return std::make_unique<physicore_mechanics_adapter>();
}

} // namespace PhysiCell
