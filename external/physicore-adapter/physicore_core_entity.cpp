#include "physicore_core_entity.h"
#include "microenvironment_adapter.h"
#include "physicore_implementation.h"
#include "../../core/PhysiCell_cell.h"

#include <algorithm>
#include <cassert>
#include <limits>
#include <memory>
#include <stdexcept>

namespace BioFVM {
namespace {

[[noreturn]] void unavailable(const char* operation)
{
	throw std::logic_error(operation);
}

}

int physicore_core_entity::ID_counter_ = 0;

physicore_core_entity::physicore_core_entity(physicore_implementation& implementation)
	: implementation_(implementation), microenvironment_(*implementation.microenvironment_), agent_(nullptr),
	  ID_(ID_counter_++)
{
	auto agents = implementation_.agents();
	gradient_cache_.resize(microenvironment_.number_of_densities(), std::vector<double>(3, 0.0));

	agent_ = agents->create();
	try {
		implementation_.entities_.push_back(this);
	} catch (...) {
		agents->remove_agent(agent_);
		throw;
	}
	agent_->volume() = 1.0;
	agent_->is_active() = 1;
}

physicore_core_entity::~physicore_core_entity()
{
	auto& entities = implementation_.entities_;
	entities.erase(std::find(entities.begin(), entities.end(), this));
	implementation_.agents_->remove_agent(agent_);
}

void physicore_core_entity::sync_diffusion_to_physicore()
{
	auto pos = agent_->position();
	std::copy_n(position_.begin(), pos.size(), pos.begin());
	agent_->is_active() = active_ ? 1 : 0;
}

void physicore_core_entity::update_voxel_index()
{
	if (!microenvironment_.get_mesh().is_position_valid(position_[0], position_[1], position_[2]))
	{
		cached_voxel_index_ = -1;
		agent_->is_active() = false;
		return;
	}
	cached_voxel_index_ = microenvironment_.nearest_voxel_index(position_);
}

void physicore_core_entity::register_microenvironment(Microenvironment_Interface* environment)
{
	if (environment != &microenvironment_)
		throw std::invalid_argument("PhysiCore agent cannot change microenvironment");
	assert(agent_->secretion_rates().size() == environment->number_of_densities());
}

Microenvironment_Interface* physicore_core_entity::get_microenvironment_interface()
{
	return &microenvironment_;
}

void physicore_core_entity::release_internalized_substrates()
{
	for (std::size_t s = 0; s < agent_->internalized_substrates().size(); ++s)
	{
		agent_->internalized_substrates()[s] /= microenvironment_.me->mesh.voxel_volume();
		agent_->internalized_substrates()[s] *= agent_->fraction_released_at_death()[s];
		microenvironment_.nearest_density_vector(cached_voxel_index_)[s] += agent_->internalized_substrates()[s];
		agent_->internalized_substrates()[s] = 0.0;
	}
}

void physicore_core_entity::set_internal_uptake_constants(double)
{
	// PhysiCore applies uptake constants in its centralized solver.
}

void physicore_core_entity::simulate_secretion_and_uptake(double)
{
	throw std::runtime_error(
		"simulate_secretion_and_uptake() not supported by physicore adapter. "
		"Physicore uses a centralized solver architecture for substrate updates. "
		"Per-agent secretion/uptake updates are incompatible with this design. "
		"Use physicore's solver methods instead.");
}

void physicore_core_entity::compute_gradient_at_voxel(
	int voxel_index, int substrate_index, std::vector<double>& gradient) const
{
	gradient.resize(3, 0.0);
	const auto indices = microenvironment_.cartesian_indices(voxel_index);
	const auto& mesh = microenvironment_.me->mesh;
	auto& solver = *microenvironment_.me->solver;
	for (int axis = 0; axis < 3; ++axis)
	{
		if (mesh.grid_shape[axis] <= 1)
			continue;
		auto lower = indices;
		auto upper = indices;
		if (indices[axis] > 0)
			--lower[axis];
		if (indices[axis] + 1 < mesh.grid_shape[axis])
			++upper[axis];
		const double rho_lower = solver.get_substrate_density(substrate_index, lower[0], lower[1], lower[2]);
		const double rho_upper = solver.get_substrate_density(substrate_index, upper[0], upper[1], upper[2]);
		gradient[axis] = (rho_upper - rho_lower) /
			((upper[axis] - lower[axis]) * mesh.voxel_shape[axis]);
	}
}

double* physicore_core_entity::nearest_density_vector()
{
	return microenvironment_.nearest_density_vector(cached_voxel_index_);
}

std::vector<double>& physicore_core_entity::nearest_gradient(int substrate_index)
{
	compute_gradient_at_voxel(cached_voxel_index_, substrate_index, gradient_cache_[substrate_index]);
	return gradient_cache_[substrate_index];
}

std::vector<std::vector<double>>& physicore_core_entity::nearest_gradient_vector()
{
	return microenvironment_.gradient_vector(cached_voxel_index_);
}

void physicore_core_entity::sync_to_physicore()
{
	if (chemotaxis_index_ < 0 || maximum_attachments_ < 0 ||
		chemotaxis_direction_ < std::numeric_limits<std::int8_t>::min() ||
		chemotaxis_direction_ > std::numeric_limits<std::int8_t>::max())
		throw std::out_of_range("Invalid PhysiCore mechanics property");
	const int type_index = PhysiCell::find_cell_definition_index(type_);
	if (type_index < 0 || static_cast<std::size_t>(type_index) >= agent_->cell_adhesion_affinities().size())
		throw std::out_of_range("Cell type is not present in the PhysiCore mechanics environment");
	sync_diffusion_to_physicore();
	agent_->agent_type_index() = static_cast<physicore::index_t>(type_index);
	agent_->is_movable() = movable_ && !out_of_domain_;
	agent_->is_motile() = motile_;
	agent_->restrict_to_2d() = restrict_to_2d_;
	agent_->chemotaxis_index() = static_cast<physicore::index_t>(chemotaxis_index_);
	agent_->chemotaxis_direction() = static_cast<std::int8_t>(chemotaxis_direction_);
	agent_->maximum_number_of_attachments() = static_cast<physicore::index_t>(maximum_attachments_);
	auto copy = [](const std::vector<double>& source, std::span<double> destination) {
		std::copy_n(source.begin(), destination.size(), destination.begin());
	};
	copy(velocity_, agent_->velocity());
	copy(previous_velocity_, agent_->previous_velocity());
	copy(migration_bias_direction_, agent_->migration_bias_direction());
	copy(motility_vector_, agent_->motility_vector());
}

void physicore_core_entity::sync_from_physicore()
{
	if (agent_->chemotaxis_index() > static_cast<physicore::index_t>(std::numeric_limits<int>::max()) ||
		agent_->maximum_number_of_attachments() > static_cast<physicore::index_t>(std::numeric_limits<int>::max()))
		throw std::out_of_range("PhysiCore mechanics property exceeds PhysiCell integer range");
	if (!out_of_domain_)
		movable_ = agent_->is_movable() != 0;
	motile_ = agent_->is_motile() != 0;
	restrict_to_2d_ = agent_->restrict_to_2d() != 0;
	chemotaxis_index_ = static_cast<int>(agent_->chemotaxis_index());
	chemotaxis_direction_ = agent_->chemotaxis_direction();
	maximum_attachments_ = static_cast<int>(agent_->maximum_number_of_attachments());
	auto copy = [](std::span<double> source, std::vector<double>& destination) {
		std::copy(source.begin(), source.end(), destination.begin());
	};
	copy(agent_->position(), position_);
	copy(agent_->velocity(), velocity_);
	copy(agent_->previous_velocity(), previous_velocity_);
	copy(agent_->migration_bias_direction(), migration_bias_direction_);
	copy(agent_->motility_vector(), motility_vector_);
}

std::vector<PhysiCell::CoreEntityPIMPL*>& physicore_core_entity::neighbors()
{
	// PhysiCore stores agent indices; the adapter must map them to owning cells.
	unavailable("PhysiCore neighbor-to-cell mapping is not implemented");
}

std::vector<std::pair<PhysiCell::CoreEntityPIMPL*, bool>>& physicore_core_entity::springs()
{
	// PhysiCore spring indices do not preserve PhysiCell's attacking-spring flag.
	unavailable("PhysiCore spring-to-cell mapping is not implemented");
}

double& physicore_core_entity::relative_maximum_attachment_distance()
{ unavailable("PhysiCore does not expose relative maximum attachment distance"); }

double& physicore_core_entity::relative_detachment_distance()
{ unavailable("PhysiCore does not expose relative detachment distance"); }

double& physicore_core_entity::maximum_attachment_rate()
{ unavailable("PhysiCore does not expose maximum attachment rate"); }

int physicore_core_entity::current_mechanics_voxel_index()
{ unavailable("PhysiCore does not expose the mechanics voxel index"); }

void physicore_core_entity::remove_self_from_all_neighbors()
{ unavailable("PhysiCore neighbor removal is not implemented"); }

void physicore_core_entity::remove_all_spring_attachments()
{ unavailable("PhysiCore spring removal is not implemented"); }

void physicore_core_entity::update_voxel_in_container()
{ unavailable("PhysiCore mechanics container update is not implemented"); }

bool physicore_core_entity::assign_position(double x, double y, double z)
{
	if (get_microenvironment_interface()->simulate_2D())
		z = 0.0;
	const auto& mesh = get_microenvironment_interface()->get_mesh();
	if (!mesh.is_position_valid(x, y, z))
		return false;
	position_[0] = x;
	position_[1] = y;
	position_[2] = z;
	update_voxel_index();
	return true;
}

bool physicore_core_entity::assign_position(const std::vector<double>& position)
{
	if (position.size() < 3)
		throw std::invalid_argument("PhysiCore position requires three coordinates");
	return assign_position(position[0], position[1], position[2]);
}

}
