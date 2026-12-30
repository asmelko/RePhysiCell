#include "physicore_core_entity.h"

#include <algorithm>
#include <stdexcept>

#include "../../BioFVM/BioFVM_basic_agent.h"
#include "microenvironment_adapter.h"

namespace BioFVM {

physicore_core_entity::physicore_core_entity(physicore_microenvironment_adapter& microenvironment)
	: microenvironment_(microenvironment),
	  agent_(microenvironment.get_physicore_microenvironment()->agents->create()),
	  ID_(take_next_basic_agent_ID()),
	  gradients_(microenvironment.number_of_densities(), std::vector<double>(3, 0.0))
{
	agent_->volume() = 1.0;
	sync_agent_activity();
}

physicore_core_entity::~physicore_core_entity()
{
	microenvironment_.get_physicore_microenvironment()->agents->remove_agent(agent_);
	microenvironment_.notify_agents_changed();
}

void physicore_core_entity::sync_agent_activity()
{
	agent_->is_active() = is_active_ && voxel_index_ >= 0;
	microenvironment_.notify_agents_changed();
}

Vector_View physicore_core_entity::position()
{
	const auto position = agent_->position();
	return { position.data(), static_cast<int>(position.size()) };
}

void physicore_core_entity::set_total_volume(double volume)
{
	agent_->volume() = volume;
	microenvironment_.notify_agents_changed();
}

void physicore_core_entity::update_voxel_index()
{
	const auto& mesh = microenvironment_.get_mesh();
	const auto position = this->position();
	if (!mesh.is_position_valid(position.get(0), position.get(1), position.get(2)))
	{
		voxel_index_ = -1;
		is_active_ = false;
		sync_agent_activity();
		return;
	}

	// PhysiCore puts positions on the upper domain boundary past the last voxel, so move them negligibly inwards.
	for (int d = 0; d < position.size(); ++d)
		position[d] = std::min(position[d], mesh.bounding_box[3 + d] - 1e-9 * mesh.dx);

	voxel_index_ = mesh.nearest_voxel_index(position);
	sync_agent_activity();
}

void physicore_core_entity::release_internalized_substrates()
{
	auto& me = *microenvironment_.get_physicore_microenvironment();

	// PhysiCore finds the voxel from the position without checking the domain bounds.
	if (!me.compute_internalized_substrates || voxel_index_ < 0)
		return;

	// The solver may keep its own copy of the agents, which is outdated if any were created or removed.
	me.solver->transfer_to_device(me);
	me.release_internalized_substrates(agent_->container_index());
	me.solver->transfer_to_host(me);
}

void physicore_core_entity::set_internal_uptake_constants(double)
{
	// PhysiCore derives the constants from the current rates and volume in its next secretion and uptake.
	microenvironment_.notify_agents_changed();
}

void physicore_core_entity::register_microenvironment(Microenvironment_Interface* microenvironment)
{
	if (microenvironment != &microenvironment_)
		throw std::invalid_argument("A PhysiCore agent cannot change its microenvironment");
}

Microenvironment_Interface* physicore_core_entity::get_microenvironment_interface() { return &microenvironment_; }

void physicore_core_entity::set_is_active(bool value)
{
	is_active_ = value;
	sync_agent_activity();
}

void physicore_core_entity::simulate_secretion_and_uptake(double)
{
	throw std::runtime_error("PhysiCore simulates secretion and uptake of all agents together. "
							 "Use Microenvironment_Interface::simulate_secretion_and_uptake() instead.");
}

double* physicore_core_entity::nearest_density_vector() { return microenvironment_.density_vector(voxel_index_); }

std::vector<double>& physicore_core_entity::nearest_gradient(int substrate_index)
{
	auto& gradient = gradients_.at(substrate_index);
	const auto values = microenvironment_.get_substrate_gradient(voxel_index_, substrate_index);
	std::copy(values.begin(), values.end(), gradient.begin());
	return gradient;
}

} // namespace BioFVM
