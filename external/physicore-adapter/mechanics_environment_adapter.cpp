#include "mechanics_environment_adapter.h"
#include "microenvironment_adapter.h"
#include "../../BioFVM/BioFVM_vector.h"

#include <algorithm>
#include <array>
#include <stdexcept>

namespace BioFVM {
namespace {

[[noreturn]] void unavailable(const char* operation)
{
	throw std::logic_error(operation);
}

void check_agent(PhysiCell::CoreEntityPIMPL* agent, physicore_microenvironment_adapter& diffusion)
{
	if (!agent || !agent->get_core_entity() || agent->get_microenvironment_interface() != &diffusion)
		throw std::invalid_argument("Agent does not belong to the PhysiCore microenvironment");
	if (agent->get_current_voxel_index() < 0 ||
		static_cast<unsigned int>(agent->get_current_voxel_index()) >= diffusion.number_of_voxels())
		throw std::out_of_range("Agent has no valid diffusion voxel");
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

}

physicore_mechanics_environment_adapter::physicore_mechanics_environment_adapter(
	physicore::mechanics::physicell::environment& environment, physicore_microenvironment_adapter& diffusion)
	: environment_(environment), diffusion_(diffusion), mesh_(environment.mesh)
{
	mesh_.create_moore_neighborhood();
}

Cartesian_Mesh& physicore_mechanics_environment_adapter::get_mechanics_mesh() { return mesh_; }
const Cartesian_Mesh& physicore_mechanics_environment_adapter::get_mechanics_mesh() const { return mesh_; }

std::vector<double>& physicore_mechanics_environment_adapter::get_max_cell_interactive_distance_in_voxel()
{ unavailable("PhysiCore does not expose per-voxel interaction distances"); }

void physicore_mechanics_environment_adapter::initialize(double x_start, double x_end,
	double y_start, double y_end, double z_start, double z_end, double voxel_size)
{
	initialize(x_start, x_end, y_start, y_end, z_start, z_end, voxel_size, voxel_size, voxel_size);
}

void physicore_mechanics_environment_adapter::initialize(double x_start, double x_end,
	double y_start, double y_end, double z_start, double z_end, double dx, double dy, double dz)
{
	if (initialized_)
		throw std::logic_error("PhysiCore mechanics environment is already initialized");
	const std::array<double, 6> bounds{x_start, y_start, z_start, x_end, y_end, z_end};
	const std::array<double, 3> spacing{dx, dy, dz};
	if (!std::equal(bounds.begin(), bounds.end(), mesh_.bounding_box.begin()) ||
		spacing != std::array<double, 3>{mesh_.dx, mesh_.dy, mesh_.dz})
		throw std::invalid_argument("PhysiCore mechanics mesh does not match the requested mesh");
	auto* diffusion = diffusion_.get_physicore_microenvironment();
	if (!diffusion || !environment_.solver || !environment_.agents || !diffusion->agents ||
		environment_.mesh.dims != diffusion->mesh.dims ||
		environment_.diffusion.get() != diffusion ||
		dynamic_cast<physicore::mechanics::physicell::mechanical_agent_container_interface*>(
			diffusion->agents.get()) != environment_.agents.get())
		throw std::logic_error("PhysiCore mechanics and diffusion must share an agent container");
	environment_.solver->initialize(environment_);
	initialized_ = true;
}

void physicore_mechanics_environment_adapter::compute_velocities(double)
{ unavailable("PhysiCore does not expose the velocity phase separately"); }

void physicore_mechanics_environment_adapter::compute_spring_attachments(double)
{ unavailable("PhysiCore does not expose the spring phase separately"); }

void physicore_mechanics_environment_adapter::update_positions(double)
{ unavailable("PhysiCore does not expose the position phase separately"); }

void physicore_mechanics_environment_adapter::update_container()
{ unavailable("PhysiCore mechanics container updates are not exposed"); }

void physicore_mechanics_environment_adapter::add_agent_to_voxel(PhysiCell::CoreEntityPIMPL*, int)
{ unavailable("PhysiCore mechanics voxel insertion is not exposed"); }

void physicore_mechanics_environment_adapter::remove_agent_from_voxel(PhysiCell::CoreEntityPIMPL*, int)
{ unavailable("PhysiCore mechanics voxel removal is not exposed"); }

void physicore_mechanics_environment_adapter::add_agent_to_outer_voxel(PhysiCell::CoreEntityPIMPL*)
{ unavailable("PhysiCore outer mechanics voxels are not exposed"); }

void physicore_mechanics_environment_adapter::register_agent(PhysiCell::CoreEntityPIMPL*)
{ unavailable("PhysiCore mechanics agent registration is not integrated"); }

void physicore_mechanics_environment_adapter::remove_agent(PhysiCell::CoreEntityPIMPL*)
{ unavailable("PhysiCore mechanics agent removal is not integrated"); }

bool physicore_mechanics_environment_adapter::contain_any_cell(int)
{ unavailable("PhysiCore mechanics voxel contents are not exposed"); }

void physicore_mechanics_environment_adapter::attach_cells_as_spring(
	PhysiCell::CoreEntityPIMPL*, PhysiCell::CoreEntityPIMPL*, bool)
{ unavailable("PhysiCore spring attachment mapping is not integrated"); }

void physicore_mechanics_environment_adapter::detach_cells_as_spring(
	PhysiCell::CoreEntityPIMPL*, PhysiCell::CoreEntityPIMPL*)
{ unavailable("PhysiCore spring attachment mapping is not integrated"); }

bool physicore_mechanics_environment_adapter::is_neighbor_voxel(
	PhysiCell::CoreEntityPIMPL*, std::vector<double>, std::vector<double>, int)
{ unavailable("PhysiCore mechanics voxel filtering is not exposed"); }

std::vector<PhysiCell::CoreEntityPIMPL*> physicore_mechanics_environment_adapter::agents_in_my_container(
	PhysiCell::CoreEntityPIMPL*)
{ unavailable("PhysiCore mechanics voxel contents are not exposed"); }

std::vector<PhysiCell::CoreEntityPIMPL*> physicore_mechanics_environment_adapter::nearby_agents(
	PhysiCell::CoreEntityPIMPL*)
{ unavailable("PhysiCore nearby-agent mapping is not integrated"); }

std::vector<PhysiCell::CoreEntityPIMPL*> physicore_mechanics_environment_adapter::nearby_interacting_agents(
	PhysiCell::CoreEntityPIMPL*)
{ unavailable("PhysiCore neighbor-to-cell mapping is not integrated"); }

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
