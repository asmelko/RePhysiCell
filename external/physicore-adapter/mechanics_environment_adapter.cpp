#include "mechanics_environment_adapter.h"
#include "microenvironment_adapter.h"
#include "physicore_agent.h"
#include "physicore_core_entity.h"
#include "physicore_implementation.h"
#include "../../BioFVM/BioFVM_vector.h"
#include "../../core/PhysiCell_cell.h"
#include <physicell/solver_registry.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace BioFVM {
namespace {

[[noreturn]] void unavailable(const char* operation)
{
	throw std::logic_error(operation);
}

void check_agent_belongs(PhysiCell::CoreEntityPIMPL* agent, physicore_microenvironment_adapter& diffusion)
{
	if (!agent || !agent->get_core_entity() || agent->get_microenvironment_interface() != &diffusion)
		throw std::invalid_argument("Agent does not belong to the PhysiCore microenvironment");
}

void check_agent(PhysiCell::CoreEntityPIMPL* agent, physicore_microenvironment_adapter& diffusion)
{
	check_agent_belongs(agent, diffusion);
	if (agent->get_current_voxel_index() < 0 ||
		static_cast<unsigned int>(agent->get_current_voxel_index()) >= diffusion.number_of_voxels())
		throw std::out_of_range("Agent has no valid diffusion voxel");
}

physicore_core_entity& get_core_entity(PhysiCell::CoreEntityPIMPL* agent,
	physicore_microenvironment_adapter& diffusion)
{
	check_agent_belongs(agent, diffusion);
	auto* core_entity = dynamic_cast<physicore_core_entity*>(agent->get_core_entity());
	if (!core_entity || !core_entity->get_physicore_agent())
		throw std::invalid_argument("Agent is not backed by a live PhysiCore agent");
	return *core_entity;
}

void advanced_chemotaxis(PhysiCell::CoreEntityPIMPL* agent,
	physicore_microenvironment_adapter& diffusion, bool normalize_each)
{
	check_agent(agent, diffusion);
	std::array<double, 3> direction{};
	for (unsigned int i = 0; i < diffusion.number_of_densities(); ++i)
	{
		auto gradient = agent->nearest_gradient(static_cast<int>(i));
		if (normalize_each)
			BioFVM::normalize(&gradient);
		for (int axis = 0; axis < 3; ++axis)
			direction[axis] += agent->chemotactic_sensitivities()[i] * gradient[axis];
	}
	BioFVM::normalize(direction.data(), 3);
	std::copy(direction.begin(), direction.end(), agent->migration_bias_direction());
}

int mechanics_voxel_index(const Cartesian_Mesh& mesh, int dims, PhysiCell::CoreEntityPIMPL* agent)
{
	std::vector<double> position{
		mesh.x_coordinates.front(), mesh.y_coordinates.front(), mesh.z_coordinates.front()};
	std::copy_n(agent->position(), dims, position.begin());
	for (int axis = dims; axis < 3; ++axis)
		position[axis] = std::clamp(position[axis], mesh.bounding_box[axis], mesh.bounding_box[axis + 3]);
	if (!mesh.is_position_valid(position[0], position[1], position[2]))
		return -1;
	return mesh.nearest_voxel_index(position);
}

std::vector<PhysiCell::CoreEntityPIMPL*> agents_in_voxel(
	const Cartesian_Mesh& mesh,
	const physicore::mechanics::physicell::environment& environment,
	physicore_implementation& implementation,
	int voxel_index);

bool is_neighbor_voxel_candidate(const Cartesian_Mesh& mesh, int dims,
	const physicore::mechanics::physicell::environment& environment,
	physicore_implementation& implementation,
	PhysiCell::CoreEntityPIMPL* agent, int other_voxel_index)
{
	if (other_voxel_index < 0 || static_cast<std::size_t>(other_voxel_index) >= mesh.voxels.size())
		throw std::out_of_range("Mechanics voxel index is out of range");
	if (mechanics_voxel_index(mesh, dims, agent) == other_voxel_index)
		return true;
	if (!environment.solver || !environment.agents)
		throw std::logic_error("PhysiCore mechanics solver is not initialized");

	double max_interaction_distance = 0.0;
	for (auto* candidate : agents_in_voxel(mesh, environment, implementation, other_voxel_index))
	{
		max_interaction_distance = std::max(max_interaction_distance,
			candidate->radius() * candidate->relative_maximum_adhesion_distance());
	}
	max_interaction_distance += agent->radius() * agent->relative_maximum_adhesion_distance();

	const auto& center = mesh.voxels[other_voxel_index].center;
	const std::array<double, 3> spacing{mesh.dx, mesh.dy, mesh.dz};
	double distance_squared = 0.0;
	for (int axis = 0; axis < dims; ++axis)
	{
		const double distance_to_face = std::max(
			std::abs(agent->position()[axis] - center[axis]) - 0.5 * spacing[axis], 0.0);
		distance_squared += distance_to_face * distance_to_face;
	}
	return distance_squared <= max_interaction_distance * max_interaction_distance;
}

std::vector<PhysiCell::CoreEntityPIMPL*> agents_in_voxel(
	const Cartesian_Mesh& mesh,
	const physicore::mechanics::physicell::environment& environment,
	physicore_implementation& implementation,
	int voxel_index)
{
	if (voxel_index < 0 || static_cast<std::size_t>(voxel_index) >= mesh.voxels.size())
		throw std::out_of_range("Mechanics voxel index is out of range");
	if (!environment.solver || !environment.agents)
		throw std::logic_error("PhysiCore mechanics solver is not initialized");

	const auto coordinates = mesh.cartesian_indices(static_cast<unsigned int>(voxel_index));
	const std::array<physicore::index_t, 3> voxel_position{
		coordinates[0], coordinates[1], coordinates[2]};
	std::vector<PhysiCell::CoreEntityPIMPL*> result;
	for (physicore::index_t index : environment.solver->get_agents_in_voxel(voxel_position))
	{
		if (index >= environment.agents->size())
			throw std::out_of_range("PhysiCore agent index is out of range");
		result.push_back(implementation.cell_at(index));
	}
	return result;
}

}

physicore_mechanics_environment_adapter::physicore_mechanics_environment_adapter(
	physicore_implementation& implementation, physicore_microenvironment_adapter& diffusion)
	: implementation_(implementation), diffusion_(diffusion)
{}

physicore::mechanics::physicell::environment& physicore_mechanics_environment_adapter::environment() const
{
	if (!environment_)
		throw std::logic_error("PhysiCore mechanics environment is not initialized");
	return *environment_;
}

physicore_mesh_wrapper& physicore_mechanics_environment_adapter::mesh() const
{
	if (!mesh_)
		throw std::logic_error("PhysiCore mechanics environment is not initialized");
	return *mesh_;
}

void physicore_mechanics_environment_adapter::set_agents(
	std::shared_ptr<physicore::mechanics::physicell::mechanical_agent_container_interface> agents,
	physicore::index_t agent_types_count)
{
	if (environment_)
	{
		environment_->agents = std::move(agents);
		environment_->agent_types_count = agent_types_count;
	}
}

namespace {

template <typename Phase>
void run_phase(physicore::mechanics::physicell::environment& environment, double dt, Phase&& phase)
{
	struct timestep_restore
	{
		physicore::real_t& target;
		physicore::real_t original;
		~timestep_restore() { target = original; }
	} restore{environment.mechanics_timestep, environment.mechanics_timestep};

	environment.mechanics_timestep = dt;
	phase();
}

}

Cartesian_Mesh& physicore_mechanics_environment_adapter::get_mechanics_mesh() { return mesh(); }
const Cartesian_Mesh& physicore_mechanics_environment_adapter::get_mechanics_mesh() const { return mesh(); }

void physicore_mechanics_environment_adapter::update_max_cell_interaction_distance_in_voxel(int, double)
{
	// PhysiCore rebuilds its spatial partition using current per-agent distances.
}

void physicore_mechanics_environment_adapter::initialize(double x_start, double x_end,
	double y_start, double y_end, double z_start, double z_end, double voxel_size)
{
	initialize(x_start, x_end, y_start, y_end, z_start, z_end, voxel_size, voxel_size, voxel_size);
}

void physicore_mechanics_environment_adapter::initialize(double x_start, double x_end,
	double y_start, double y_end, double z_start, double z_end, double dx, double dy, double dz)
{
	if (environment_)
		throw std::logic_error("PhysiCore mechanics environment is already initialized");
	auto* diffusion = diffusion_.get_physicore_microenvironment();
	if (!diffusion)
		throw std::logic_error("PhysiCore microenvironment must be configured before mechanics");
	const std::array<double, 3> mins{x_start, y_start, z_start};
	const std::array<double, 3> maxs{x_end, y_end, z_end};
	const std::array<double, 3> spacing{dx, dy, dz};
	std::array<physicore::sindex_t, 3> native_mins, native_maxs;
	std::array<physicore::index_t, 3> native_spacing;
	for (std::size_t axis = 0; axis < 3; ++axis)
	{
		native_mins[axis] = static_cast<physicore::sindex_t>(mins[axis]);
		native_maxs[axis] = static_cast<physicore::sindex_t>(maxs[axis]);
		native_spacing[axis] = static_cast<physicore::index_t>(spacing[axis]);
	}

	physicore::cartesian_mesh native_mesh(diffusion->mesh.dims, native_mins, native_maxs, native_spacing);

	const auto agent_types_count =
		static_cast<physicore::index_t>(std::max<std::size_t>(1, PhysiCell::cell_definitions_by_index.size()));
	auto agents = implementation_.agents();
	auto native = std::make_unique<physicore::mechanics::physicell::environment>(
		native_mesh, agent_types_count, diffusion->substrates_count, 0.1);

	native->agents = agents;
	native->diffusion = std::shared_ptr<physicore::reactions_diffusion::reactions_diffusion_interface>(
		diffusion, [](physicore::reactions_diffusion::reactions_diffusion_interface*) {});
	native->solver = physicore::mechanics::physicell::solver_registry::instance().get("openmp_solver");
	if (!native->solver)
		throw std::runtime_error("PhysiCore OpenMP mechanics solver is not registered");

	auto wrapper = std::make_unique<physicore_mesh_wrapper>(native->mesh);
	native->solver->initialize(*native);
	environment_ = std::move(native);
	mesh_ = std::move(wrapper);
}

void physicore_mechanics_environment_adapter::compute_velocities(double dt)
{
	if (!environment_)
		throw std::logic_error("PhysiCore mechanics environment is not initialized");
	if (!environment().agents)
		return;
	neighbors_current_ = false;
	run_phase(environment(), dt, [&] { environment().compute_velocities(); });
	neighbors_current_ = true;
}

void physicore_mechanics_environment_adapter::compute_spring_attachments(double dt)
{
	if (!environment_)
		throw std::logic_error("PhysiCore mechanics environment is not initialized");
	if (!environment().agents)
		return;
	run_phase(environment(), dt, [&] { environment().compute_spring_attachments(); });
}

void physicore_mechanics_environment_adapter::update_positions(double dt)
{
	if (!environment_)
		throw std::logic_error("PhysiCore mechanics environment is not initialized");
	if (!environment().agents)
		return;
	run_phase(environment(), dt, [&] { environment().update_positions(); });
	neighbors_current_ = false;
}

void physicore_mechanics_environment_adapter::update_container()
{
	// PhysiCore's solver updates its spatial partition when the next mechanics phase starts.
}

void physicore_mechanics_environment_adapter::add_agent_to_voxel(PhysiCell::CoreEntityPIMPL*, int)
{
	// PhysiCore rebuilds its spatial partition during mechanics phases.
}

void physicore_mechanics_environment_adapter::remove_agent_from_voxel(PhysiCell::CoreEntityPIMPL*, int)
{
	// PhysiCore rebuilds its spatial partition during mechanics phases.
}

void physicore_mechanics_environment_adapter::add_agent_to_outer_voxel(PhysiCell::CoreEntityPIMPL*)
{ 
	// PhysiCore deletes agents from outer voxels during mechanics phases.
}

void physicore_mechanics_environment_adapter::register_agent(PhysiCell::CoreEntityPIMPL*)
{
	// PhysiCore's container already holds the agent and the solver picks it up in the next mechanics phase.
}

void physicore_mechanics_environment_adapter::remove_agent(PhysiCell::CoreEntityPIMPL*)
{
	// PhysiCore's container drops the agent with its core entity; only the cached neighbor indices go stale.
	neighbors_current_ = false;
}

bool physicore_mechanics_environment_adapter::contain_any_cell(int voxel_index)
{
	if (voxel_index < 0 || static_cast<std::size_t>(voxel_index) >= mesh().voxels.size())
		throw std::out_of_range("Mechanics voxel index is out of range");
	return !agents_in_voxel(mesh(), environment(), implementation_, voxel_index).empty();
}

void physicore_mechanics_environment_adapter::flag_cell_for_removal(PhysiCell::CoreEntityPIMPL* agent)
{
	auto& core_entity = get_core_entity(agent, diffusion_);
	auto* native_agent = static_cast<physicore::mechanics::physicell::mechanical_agent_interface*>(
		core_entity.get_physicore_agent());
	#pragma omp critical(physicore_cell_removal_flag)
	{
		native_agent->flag() = physicore::mechanics::physicell::cell_flag_t::REMOVE;
	}
}

std::size_t physicore_mechanics_environment_adapter::remove_flagged_cells(void (*delete_cell)(int))
{
	if (!environment_)
		throw std::logic_error("PhysiCore mechanics environment is not initialized");
	if (!environment().agents)
		return 0;
	using native_agent = physicore::mechanics::physicell::mechanical_agent_interface;
	struct pending_removal
	{
		PhysiCell::CoreEntityPIMPL* cell;
		physicore_core_entity* core_entity;
		native_agent* native;
	};

	std::vector<pending_removal> pending;
	pending.reserve(environment().agents->size());
	for (physicore::index_t i = 0; i < environment().agents->size(); ++i)
	{
		auto* native = environment().agents->get_agent_at(i);
		if (native->flag() != physicore::mechanics::physicell::cell_flag_t::REMOVE)
			continue;
		if (!delete_cell)
			throw std::invalid_argument("A cell deletion callback is required to remove flagged cells");
		auto* cell = implementation_.cell_at(i);
		auto* core_entity = dynamic_cast<physicore_core_entity*>(cell->get_core_entity());
		core_entity->cache_internalized_substrates_for_removal();
		pending.push_back({cell, core_entity, native});
	}

	if (pending.empty())
		return 0;
	std::vector<pending_removal> removed;
	removed.reserve(pending.size());
	const std::size_t removed_count = environment().remove_flagged_cells(
		[&](native_agent* native) {
			auto found = std::find_if(pending.begin(), pending.end(),
				[native](const pending_removal& item) { return item.native == native; });
			if (found != pending.end())
				removed.push_back(*found);
		});

	for (const auto& removal : removed)
	{
		removal.core_entity->release_physicore_agent();
	}
	neighbors_current_ = false;
	for (const auto& removal : removed)
		delete_cell(removal.cell->index());
	if (removed_count != removed.size())
		throw std::logic_error("PhysiCore removed a different number of cells than it reported");
	return removed_count;
}

void physicore_mechanics_environment_adapter::attach_cells_as_spring(
	PhysiCell::CoreEntityPIMPL*, PhysiCell::CoreEntityPIMPL*, bool)
{ unavailable("PhysiCore spring attachment mapping is not integrated"); }

void physicore_mechanics_environment_adapter::detach_cells_as_spring(
	PhysiCell::CoreEntityPIMPL*, PhysiCell::CoreEntityPIMPL*)
{ unavailable("PhysiCore spring attachment mapping is not integrated"); }

bool physicore_mechanics_environment_adapter::is_neighbor_voxel(
	PhysiCell::CoreEntityPIMPL* agent, std::vector<double>, std::vector<double>, int other_index)
{
	get_core_entity(agent, diffusion_);
	const int voxel_index = mechanics_voxel_index(
		mesh(), static_cast<int>(environment().mesh.dims), agent);
	if (voxel_index < 0 || static_cast<std::size_t>(voxel_index) >= mesh().voxels.size())
		throw std::out_of_range("Agent has no valid mechanics voxel");
	return is_neighbor_voxel_candidate(mesh(), static_cast<int>(environment().mesh.dims), environment(),
		implementation_, agent, other_index);
}

std::vector<PhysiCell::CoreEntityPIMPL*> physicore_mechanics_environment_adapter::agents_in_my_container(
	PhysiCell::CoreEntityPIMPL* agent)
{
	get_core_entity(agent, diffusion_);
	const int voxel_index = mechanics_voxel_index(
		mesh(), static_cast<int>(environment().mesh.dims), agent);
	if (voxel_index < 0 || static_cast<std::size_t>(voxel_index) >= mesh().voxels.size())
		throw std::out_of_range("Agent has no valid mechanics voxel");

	return agents_in_voxel(mesh(), environment(), implementation_, voxel_index);
}

std::vector<PhysiCell::CoreEntityPIMPL*> physicore_mechanics_environment_adapter::nearby_agents(
	PhysiCell::CoreEntityPIMPL* agent)
{
	get_core_entity(agent, diffusion_);
	const int voxel_index = mechanics_voxel_index(
		mesh(), static_cast<int>(environment().mesh.dims), agent);
	if (voxel_index < 0 || static_cast<std::size_t>(voxel_index) >= mesh().voxels.size())
		throw std::out_of_range("Agent has no valid mechanics voxel");

	std::vector<PhysiCell::CoreEntityPIMPL*> result;
	auto add_voxel_agents = [&](int index) {
		if (index != voxel_index &&
			!is_neighbor_voxel_candidate(mesh(), static_cast<int>(environment().mesh.dims), environment(),
				implementation_, agent, index))
			return;
		auto voxel_agents = agents_in_voxel(mesh(), environment(), implementation_, index);
		result.insert(result.end(), voxel_agents.begin(), voxel_agents.end());
	};
	add_voxel_agents(voxel_index);
	for (int neighbor_index : mesh().moore_connected_voxel_indices[voxel_index])
		add_voxel_agents(neighbor_index);
	return result;
}

std::vector<PhysiCell::CoreEntityPIMPL*> physicore_mechanics_environment_adapter::nearby_interacting_agents(
	PhysiCell::CoreEntityPIMPL* agent)
{
	std::vector<PhysiCell::CoreEntityPIMPL*> result;
	auto& core_entity = get_core_entity(agent, diffusion_);
	if (!neighbors_current_)
		return result;

	auto* native = static_cast<physicore::mechanics::physicell::mechanical_agent_interface*>(
		core_entity.get_physicore_agent());
	for (physicore::index_t index : native->neighbors())
	{
		if (index >= environment().agents->size())
			throw std::out_of_range("PhysiCore neighbor index is out of range");
		result.push_back(implementation_.cell_at(index));
	}
	return result;
}

void physicore_mechanics_environment_adapter::standard_add_basement_membrane_interactions(
	PhysiCell::CoreEntityPIMPL*, double)
{ unavailable("PhysiCore basement membrane callbacks are not integrated"); }

void physicore_mechanics_environment_adapter::standard_domain_edge_avoidance_interactions(
	PhysiCell::CoreEntityPIMPL*, double)
{ unavailable("PhysiCore domain edge callbacks are not integrated"); }

double physicore_mechanics_environment_adapter::distance_to_domain_edge(PhysiCell::CoreEntityPIMPL*)
{ unavailable("PhysiCore domain edge callbacks are not integrated"); }

void physicore_mechanics_environment_adapter::dynamic_spring_attachments(PhysiCell::CoreEntityPIMPL*, double)
{ unavailable("PhysiCore spring callbacks are not integrated"); }

void physicore_mechanics_environment_adapter::standard_elastic_contact_function(
	PhysiCell::CoreEntityPIMPL*, PhysiCell::CoreEntityPIMPL*, double)
{ unavailable("PhysiCore spring callbacks are not integrated"); }

void physicore_mechanics_environment_adapter::standard_elastic_contact_function_confluent_rest_length(
	PhysiCell::CoreEntityPIMPL*, PhysiCell::CoreEntityPIMPL*, double)
{ unavailable("PhysiCore spring callbacks are not integrated"); }

void physicore_mechanics_environment_adapter::chemotaxis_function(PhysiCell::CoreEntityPIMPL* agent, double)
{
	check_agent(agent, diffusion_);
	int substrate = agent->chemotaxis_index();
	if (substrate < 0 || static_cast<unsigned int>(substrate) >= diffusion_.number_of_densities())
		throw std::out_of_range("PhysiCore chemotaxis substrate is out of range");
	auto gradient = agent->nearest_gradient(substrate);
	for (double& value : gradient)
		value *= agent->chemotaxis_direction();
	BioFVM::normalize(&gradient);
	std::copy_n(gradient.begin(), 3, agent->migration_bias_direction());
}

void physicore_mechanics_environment_adapter::advanced_chemotaxis_function_normalized(
	PhysiCell::CoreEntityPIMPL* agent, double)
{ advanced_chemotaxis(agent, diffusion_, true); }

void physicore_mechanics_environment_adapter::advanced_chemotaxis_function(
	PhysiCell::CoreEntityPIMPL* agent, double)
{ advanced_chemotaxis(agent, diffusion_, false); }

}
