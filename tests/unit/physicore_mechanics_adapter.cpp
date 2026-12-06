#include "../../external/physicore-adapter/mechanics_environment_adapter.h"
#include "../../external/physicore-adapter/microenvironment_adapter.h"
#include "../../external/physicore-adapter/physicore_implementation.h"
#include "../../external/physicore-adapter/physicore_core_entity.h"

#include <cmath>
#include <memory>
#include <stdexcept>

namespace {

namespace pc = physicore;
namespace mech = physicore::mechanics::physicell;
namespace rd = physicore::reactions_diffusion::biofvm;

void check(bool value, const char* message)
{
	if (!value)
		throw std::runtime_error(message);
}

class test_solver : public mech::solver
{
public:
	int initializations = 0;
	void initialize(mech::environment&) override { ++initializations; }
	void solve(mech::environment&, pc::index_t) override
	{ throw std::logic_error("The combined solver must not be used"); }
	mech::migration_bias_func_ptr create_migration_bias_functor(mech::environment&, mech::migration_bias_type) override
	{ return {}; }
};

}

int main(int argc, char** argv)
{
	if (argc != 2)
		throw std::invalid_argument("Expected a PhysiCell configuration file");
	BioFVM::physicore_implementation implementation;
	auto& diffusion_adapter = static_cast<BioFVM::physicore_microenvironment_adapter&>(
		*implementation.get_microenvironment());
	check(diffusion_adapter.setup_microenvironment_from_XML(argv[1]), "Diffusion configuration failed");
	diffusion_adapter.initialize();
	auto* diffusion = diffusion_adapter.get_physicore_microenvironment();

	auto agents = implementation.agents();
	mech::environment mechanics(diffusion->mesh, 1, diffusion->substrates_count, 0.1);
	auto solver = std::make_unique<test_solver>();
	auto* solver_ptr = solver.get();
	mechanics.solver = std::move(solver);
	BioFVM::physicore_mechanics_environment_adapter adapter(mechanics, diffusion_adapter);
	auto& mesh = adapter.get_mechanics_mesh();
	check(mesh.voxels.size() == diffusion->mesh.voxel_count() &&
		mesh.moore_connected_voxel_indices.size() == mesh.voxels.size(), "Mechanics mesh mismatch");
	auto initialize = [&] {
		adapter.initialize(mesh.bounding_box[0], mesh.bounding_box[3], mesh.bounding_box[1],
			mesh.bounding_box[4], mesh.bounding_box[2], mesh.bounding_box[5], mesh.dx, mesh.dy, mesh.dz);
	};
	bool rejected = false;
	try { initialize(); } catch (const std::logic_error&) { rejected = true; }
	check(rejected && solver_ptr->initializations == 0, "Disconnected environments must be rejected");

	mechanics.diffusion = std::shared_ptr<pc::reactions_diffusion::reactions_diffusion_interface>(
		diffusion, [](auto*) {});
	rejected = false;
	try { initialize(); } catch (const std::logic_error&) { rejected = true; }
	check(rejected && solver_ptr->initializations == 0, "Distinct agent containers must be rejected");
	mechanics.agents = agents;
	rejected = false;
	try {
		adapter.initialize(mesh.bounding_box[0], mesh.bounding_box[3] + 1, mesh.bounding_box[1],
			mesh.bounding_box[4], mesh.bounding_box[2], mesh.bounding_box[5], mesh.dx, mesh.dy, mesh.dz);
	} catch (const std::invalid_argument&) { rejected = true; }
	check(rejected && solver_ptr->initializations == 0, "Mismatched mechanics mesh must be rejected");
	initialize();
	check(solver_ptr->initializations == 1, "Mechanics solver was not initialized");
	rejected = false;
	try { initialize(); } catch (const std::logic_error&) { rejected = true; }
	check(rejected && solver_ptr->initializations == 1, "Mechanics initialization must not run twice");
	rejected = false;
	try { adapter.compute_velocities(0.1); } catch (const std::logic_error&) { rejected = true; }
	check(rejected, "Unavailable velocity phase must fail explicitly");

	{
		PhysiCell::CoreEntityPIMPL empty;
		rejected = false;
		try { adapter.chemotaxis_function(&empty, 0.1); } catch (const std::invalid_argument&) { rejected = true; }
		check(rejected, "An empty cell must be rejected");
		PhysiCell::CoreEntityPIMPL cell(new BioFVM::physicore_core_entity(implementation));
		rejected = false;
		try { adapter.chemotaxis_function(&cell, 0.1); } catch (const std::out_of_range&) { rejected = true; }
		check(rejected, "A cell without a diffusion voxel must be rejected");
		check(cell.assign_position(10, 20, 0), "Position assignment failed");
		auto voxel = diffusion_adapter.nearest_cartesian_indices(cell.position());
		diffusion_adapter.density_vector(voxel[0] - 1, voxel[1], voxel[2])[0] = 1;
		diffusion_adapter.density_vector(voxel[0] + 1, voxel[1], voxel[2])[0] = 3;
		diffusion_adapter.density_vector(voxel[0], voxel[1] - 1, voxel[2])[1] = 1;
		diffusion_adapter.density_vector(voxel[0], voxel[1] + 1, voxel[2])[1] = 5;
		cell.chemotaxis_index() = 0;
		cell.chemotaxis_direction() = -1;
		adapter.chemotaxis_function(&cell, 0.1);
		check(std::abs(cell.migration_bias_direction()[0] + 1) < 1e-10, "Simple chemotaxis mismatch");
		cell.chemotactic_sensitivities()[0] = 1;
		cell.chemotactic_sensitivities()[1] = 1;
		adapter.advanced_chemotaxis_function(&cell, 0.1);
		check(std::abs(cell.migration_bias_direction()[0] - 1 / std::sqrt(5.0)) < 1e-10 &&
			std::abs(cell.migration_bias_direction()[1] - 2 / std::sqrt(5.0)) < 1e-10,
			"Advanced chemotaxis mismatch");
		adapter.advanced_chemotaxis_function_normalized(&cell, 0.1);
		check(std::abs(cell.migration_bias_direction()[0] - 1 / std::sqrt(2.0)) < 1e-10 &&
			std::abs(cell.migration_bias_direction()[1] - 1 / std::sqrt(2.0)) < 1e-10,
			"Normalized advanced chemotaxis mismatch");
		cell.chemotaxis_index() = static_cast<int>(diffusion->substrates_count);
		rejected = false;
		try { adapter.chemotaxis_function(&cell, 0.1); } catch (const std::out_of_range&) { rejected = true; }
		check(rejected, "Invalid chemotaxis substrate must be rejected");
	}
}
