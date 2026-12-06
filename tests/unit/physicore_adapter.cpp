#include "../../external/physicore-adapter/physicore_implementation.h"
#include "../../external/physicore-adapter/microenvironment_adapter.h"
#include "../../external/physicore-adapter/physicore_core_entity.h"
#include "../../core/PhysiCell_cell.h"

#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>

namespace {

void check(bool value, const char* message)
{
	if (!value)
		throw std::runtime_error(message);
}
}

int main(int argc, char** argv)
{
	if (argc != 2)
		throw std::invalid_argument("Expected a PhysiCell configuration file");

	BioFVM::physicore_implementation implementation;
	PhysiCell::CoreImplementation::set_instance(&implementation);
	auto* env = static_cast<BioFVM::physicore_microenvironment_adapter*>(implementation.get_microenvironment());
	check(env->setup_microenvironment_from_XML(argv[1]), "Configuration failed");
	env->initialize();
	auto* diffusion = env->get_physicore_microenvironment();

	bool rejected = false;
	try {
		BioFVM::physicore_implementation unconfigured_implementation;
		BioFVM::physicore_core_entity unconfigured(unconfigured_implementation);
	} catch (const std::runtime_error&) {
		rejected = true;
	}
	check(rejected, "Agent construction without a configured microenvironment must fail");

	auto agents = implementation.agents();
	check(diffusion->agents == agents && agents->size() == 0, "Agent container not installed");
	PhysiCell::cell_definition_indices_by_type[5] = 0;
	{
		BioFVM::physicore_core_entity entity(implementation);
		auto* backend = agents->get_agent_at(0);
		entity.ID() = 42;
		entity.index() = 9;
		entity.type() = 5;
		entity.is_active() = false;
		entity.velocity()[0] = 2;
		entity.is_motile() = true;
		entity.secretion_rates()[0] = 3;
		check(entity.assign_position(10, 20, 0), "Position assignment failed");
		entity.sync_to_physicore();
		check(entity.ID() == 42 && entity.index() == 9, "Identity is not mutable");
		check(backend->position()[0] == 10 && backend->position()[1] == 20, "Position not synchronized");
		check(!backend->is_active() && backend->is_motile(), "Activity not synchronized");
		check(backend->velocity()[0] == 2 && backend->secretion_rates()[0] == 3, "Agent data not shared");
		check(entity.get_current_voxel_index() == env->nearest_voxel_index(entity.position()), "Voxel not updated");
		check(env->nearest_voxel_index(std::vector<double>{10, 20, 0}) ==
			env->nearest_voxel_index(entity.position()), "Position overload mismatch");
		auto voxel = env->nearest_cartesian_indices(entity.position());
		env->density_vector(voxel[0] - 1, voxel[1], voxel[2])[0] = 1.0;
		env->density_vector(voxel[0] + 1, voxel[1], voxel[2])[0] = 3.0;
		check(std::abs(entity.nearest_gradient(0)[0] - 1.0 / env->get_mesh().dx) < 1e-12,
			"Diffusion gradient mismatch");
		double previous_density = entity.nearest_density_vector()[0];
		entity.internalized_total_substrates()[0] = 4;
		entity.fraction_released_at_death()[0] = 0.5;
		entity.release_internalized_substrates();
		check(std::abs(entity.nearest_density_vector()[0] -
			(previous_density + 2.0 / diffusion->mesh.voxel_volume())) < 1e-12 &&
			entity.internalized_total_substrates()[0] == 0, "Internalized substrate release mismatch");
		entity.position()[0] = 30;
		entity.type() = -1;
		env->simulate_time_step(diffusion->diffusion_timestep);
		check(backend->position()[0] == 30 && !backend->is_active(),
			"Diffusion solver did not synchronize entity independently of mechanics");
		rejected = false;
		try {
			env->setup_microenvironment_from_XML(argv[1]);
		} catch (const std::logic_error&) {
			rejected = true;
		}
		check(rejected, "Reconfiguration with live agents must fail");
	}
	check(agents->size() == 0, "Agent not removed");
	{
		auto first = std::make_unique<BioFVM::physicore_core_entity>(implementation);
		auto second = std::make_unique<BioFVM::physicore_core_entity>(implementation);
		second->position()[0] = 30;
		first.reset();
		second->sync_diffusion_to_physicore();
		check(agents->get_agent_at(0)->position()[0] == 30, "Remaining agent not preserved after removal");
	}
	rejected = false;
	try {
		env->simulate_time_step(2 * diffusion->diffusion_timestep);
	} catch (const std::invalid_argument&) {
		rejected = true;
	}
	check(rejected, "Mismatched timestep must fail");
	env->simulate_time_step(diffusion->diffusion_timestep);
	rejected = false;
	try {
		implementation.create_core_entity(nullptr);
	} catch (const std::logic_error&) {
		rejected = true;
	}
	check(rejected, "Factory must be unavailable without phased mechanics");
	PhysiCell::CoreImplementation::set_instance(nullptr);
}
