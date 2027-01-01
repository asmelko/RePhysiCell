#include "mechanics_adapter.h"

#include <common/generic_agent_solver.h>
#include <physicell/environment.h>
#include <physicell/solver_registry.h>

#include <algorithm>
#include <cmath>

#include "../../core/PhysiCell_main_mechanics_environment.h"

namespace PhysiCell {

using physicore::index_t;
using physicore::sindex_t;
using physicore::mechanics::physicell::mechanical_agent_data;

namespace {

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

	data.state_data.is_movable[i] = cell.is_movable;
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

// The rest of standard_update_cell_velocity(), with the forces between cells taken from PhysiCore
void store_cell(Cell& cell, index_t i, const mechanical_agent_data& data, const std::vector<Cell*>& cells, double dt)
{
	if (cell.functions.add_cell_basement_membrane_interactions)
		cell.functions.add_cell_basement_membrane_interactions(&cell, cell.phenotype, dt);

	cell.state.simple_pressure = data.state_data.simple_pressure[i];

	cell.state.neighbors.clear();
	for (const index_t neighbor : data.state_data.neighbors[i])
		cell.state.neighbors.push_back(cells[neighbor]);

	const index_t dims = data.base_data.dims;
	for (index_t d = 0; d < dims; ++d)
		cell.velocity[d] += data.velocity[i * dims + d];

	cell.update_motility_vector(dt);
	cell.velocity += cell.phenotype.motility.motility_vector;
}

// Springs also change outside of the mechanics (attacks, divisions, deaths), so they are copied in each step.
void load_springs(Cell& cell, index_t i, mechanical_agent_data& data)
{
	const index_t dims = data.base_data.dims;
	const auto position = cell.position();
	for (index_t d = 0; d < dims; ++d)
	{
		data.base_data.positions[i * dims + d] = position[d];
		data.velocity[i * dims + d] = 0;
	}

	const Mechanics& mechanics = cell.phenotype.mechanics;
	data.mechanics_data.attachment_elastic_constant[i] = mechanics.attachment_elastic_constant;
	data.mechanics_data.attachment_rate[i] = mechanics.attachment_rate;
	data.mechanics_data.detachment_rate[i] = cell.is_out_of_domain ? 0 : mechanics.detachment_rate;
	data.mechanics_data.maximum_number_of_attachments[i] = mechanics.maximum_number_of_attachments;

	auto& springs = data.state_data.springs[i];
	springs.clear();
	for (Cell* other : cell.state.spring_attachments)
	{
		const bool attacking = cell.phenotype.cell_interactions.pAttackTarget == other
							   || other->phenotype.cell_interactions.pAttackTarget == &cell;
		springs.emplace_back(other->index(), attacking);
	}
}

void store_springs(Cell& cell, index_t i, const mechanical_agent_data& data, const std::vector<Cell*>& cells)
{
	cell.state.spring_attachments.clear();
	for (const auto& [other, attacking] : data.state_data.springs[i])
		cell.state.spring_attachments.push_back(cells[other]);

	const index_t dims = data.base_data.dims;
	for (index_t d = 0; d < dims; ++d)
		cell.velocity[d] += data.velocity[i * dims + d];
}

// Cells own their data, so it is copied to PhysiCore and back in each step. PhysiCore agents are only a
// buffer: agent i holds the data of (*all_cells)[i] in compute_velocities() and compute_spring_attachments().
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
	void compute_spring_attachments(double dt) override;
	void update_cell_container() override;
};

void physicore_mechanics_adapter::initialize(const BioFVM::Cartesian_Mesh& mechanics_mesh)
{
	const auto& box = mechanics_mesh.bounding_box;
	const auto lower = [&](int d) { return static_cast<sindex_t>(std::floor(box[d])); };
	const auto upper = [&](int d) { return static_cast<sindex_t>(std::ceil(box[3 + d])); };
	const auto voxel_size =
		static_cast<index_t>(std::ceil(std::max({ mechanics_mesh.dx, mechanics_mesh.dy, mechanics_mesh.dz })));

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
		environment_->mechanics_voxel_size = mesh_.voxel_shape[0];
		environment_->random_seed = physicell_random_seed;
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

#pragma omp parallel
	{
#pragma omp for
		for (long long i = 0; i < cells_count; ++i)
			load_cell(*cells[i], i, data, mesh_);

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

void physicore_mechanics_adapter::compute_spring_attachments(double dt)
{
	const std::vector<Cell*>& cells = *all_cells;
	const auto cells_count = static_cast<long long>(cells.size());

	bool has_springs = false;
	bool has_custom_neighbors = false;
#pragma omp parallel for reduction(|| : has_springs, has_custom_neighbors)
	for (long long i = 0; i < cells_count; ++i)
	{
		const Cell& cell = *cells[i];
		has_springs =
			has_springs || cell.phenotype.mechanics.attachment_rate > 0 || !cell.state.spring_attachments.empty();
		has_custom_neighbors = has_custom_neighbors || (!cell.is_out_of_domain && !uses_standard_velocity(cell));
	}

	// Nothing to attach, detach or pull
	if (!has_springs)
		return;

	// Cells without the standard velocity function may have different neighbors than PhysiCore found.
	if (has_custom_neighbors)
	{
		MainMechanicsEnvironment::compute_spring_attachments(dt);
		return;
	}

	// The cells have not changed since compute_velocities(), so PhysiCore still has their neighbors.
	auto& data = retrieve_agent_data(*environment_->agents);
	environment_->mechanics_timestep = dt;

#pragma omp parallel
	{
#pragma omp for
		for (long long i = 0; i < cells_count; ++i)
			load_springs(*cells[i], i, data);

		environment_->compute_spring_attachments();

#pragma omp for
		for (long long i = 0; i < cells_count; ++i)
			store_springs(*cells[i], i, data, cells);
	}
}

// Only cells that changed their voxel or left the domain modify the container and other cells. There are few of them,
// so they are collected in parallel and then updated one by one, in the same order as in the original mechanics.
void physicore_mechanics_adapter::update_cell_container()
{
	const std::vector<Cell*>& cells = *all_cells;
	const auto cells_count = static_cast<long long>(cells.size());

	std::vector<std::vector<Cell*>> changed_cells_of_threads(omp_get_max_threads());

#pragma omp parallel
	{
		auto& changed = changed_cells_of_threads[omp_get_thread_num()];

		// The static schedule gives each thread one range of cells, in the order of the threads.
#pragma omp for schedule(static)
		for (long long i = 0; i < cells_count; ++i)
		{
			Cell& cell = *cells[i];
			const int voxel = cell.get_current_mechanics_voxel_index();

			if (cell.is_out_of_domain)
			{
				if (voxel >= 0)
					changed.push_back(&cell);
			}
			else if (cell.is_movable)
			{
				if (cell.get_container()->underlying_mesh.nearest_voxel_index(cell.position()) == voxel)
					cell.update_voxel_index();
				else
					changed.push_back(&cell);
			}
		}
	}

	for (const auto& changed : changed_cells_of_threads)
		for (Cell* cell : changed)
		{
			if (cell->is_out_of_domain)
				cell->isolate_from_domain();
			else
				cell->update_voxel_in_container();
		}
}

} // namespace

std::unique_ptr<Mechanics_Environment_Interface> create_physicore_mechanics()
{
	return std::make_unique<physicore_mechanics_adapter>();
}

} // namespace PhysiCell
