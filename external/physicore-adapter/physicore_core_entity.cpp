#include "physicore_core_entity.h"
#include "microenvironment_adapter.h"
#include "physicore_implementation.h"
#include "../../core/PhysiCell_cell.h"
#include "../../mechanics/PhysiCell_mechanics_environment_interface.h"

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
	agent_->volume() = 1.0;
	agent_->is_active() = 1;
	agent_->is_movable() = 1;
}

physicore_core_entity::~physicore_core_entity()
{
	if (agent_)
		implementation_.agents_->remove_agent(agent_);
}

void physicore_core_entity::set_type(int value)
{
	const int type_index = PhysiCell::find_cell_definition_index(value);
	if (type_index < 0 || static_cast<std::size_t>(type_index) >= agent_->cell_adhesion_affinities().size())
		throw std::out_of_range("Cell type is not present in the PhysiCore mechanics environment");
	type_ = value;
	agent_->agent_type_index() = static_cast<physicore::index_t>(type_index);
}

std::array<double, 3> physicore_core_entity::position_3d()
{
	std::array<double, 3> position{0.0, 0.0, 0.0};
	auto span = agent_->position();
	std::copy_n(span.begin(), std::min<std::size_t>(span.size(), position.size()), position.begin());
	return position;
}

void physicore_core_entity::update_voxel_index()
{
	const auto position = position_3d();
	if (!microenvironment_.get_mesh().is_position_valid(position[0], position[1], position[2]))
	{
		cached_voxel_index_ = -1;
		agent_->is_active() = false;
		return;
	}
	cached_voxel_index_ = microenvironment_.nearest_voxel_index(agent_->position().data());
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
	microenvironment_.get_physicore_microenvironment()->release_internalized_substrates(index_);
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

std::array<double, 3> physicore_core_entity::get_substrate_gradient(std::size_t substrate_index) const
{
	if (cached_voxel_index_ < 0)
		throw std::out_of_range("Cannot get substrate gradient for an out-of-domain entity");
	if (substrate_index >= gradient_cache_.size())
		throw std::out_of_range("Invalid substrate index for gradient query");

	return microenvironment_.get_physicore_microenvironment()->get_substrate_gradient(
		static_cast<physicore::index_t>(substrate_index), agent_->position());
}

double* physicore_core_entity::nearest_density_vector()
{
	return microenvironment_.nearest_density_vector(cached_voxel_index_);
}

std::vector<double>& physicore_core_entity::nearest_gradient(int substrate_index)
{
	if (substrate_index < 0)
		throw std::out_of_range("Invalid substrate index for gradient query");
	auto& gradient = gradient_cache_.at(static_cast<std::size_t>(substrate_index));
	const auto values = get_substrate_gradient(static_cast<std::size_t>(substrate_index));
	std::copy(values.begin(), values.end(), gradient.begin());
	return gradient;
}

std::vector<std::vector<double>>& physicore_core_entity::nearest_gradient_vector()
{
	for (std::size_t substrate_index = 0; substrate_index < gradient_cache_.size(); ++substrate_index)
	{
		const auto values = get_substrate_gradient(substrate_index);
		std::copy(values.begin(), values.end(), gradient_cache_[substrate_index].begin());
	}
	return gradient_cache_;
}

bool physicore_core_entity::is_movable()
{ return agent_->is_movable() != 0; }

void physicore_core_entity::set_is_movable(bool value)
{ agent_->is_movable() = value ? 1 : 0; }

bool physicore_core_entity::is_motile()
{ return agent_->is_motile() != 0; }

void physicore_core_entity::set_is_motile(bool value)
{ agent_->is_motile() = value ? 1 : 0; }

bool physicore_core_entity::restrict_to_2d()
{ return agent_->restrict_to_2d() != 0; }

void physicore_core_entity::set_restrict_to_2d(bool value)
{ agent_->restrict_to_2d() = value ? 1 : 0; }

int physicore_core_entity::chemotaxis_index()
{
	if (agent_->chemotaxis_index() > static_cast<physicore::index_t>(std::numeric_limits<int>::max()))
		throw std::out_of_range("PhysiCore mechanics property exceeds PhysiCell integer range");
	return static_cast<int>(agent_->chemotaxis_index());
}

void physicore_core_entity::set_chemotaxis_index(int value)
{
	if (value < 0)
		throw std::out_of_range("Invalid PhysiCore mechanics property");
	agent_->chemotaxis_index() = static_cast<physicore::index_t>(value);
}

int physicore_core_entity::chemotaxis_direction()
{ return agent_->chemotaxis_direction(); }

void physicore_core_entity::set_chemotaxis_direction(int value)
{
	if (value < std::numeric_limits<std::int8_t>::min() || value > std::numeric_limits<std::int8_t>::max())
		throw std::out_of_range("Invalid PhysiCore mechanics property");
	agent_->chemotaxis_direction() = static_cast<std::int8_t>(value);
}

int physicore_core_entity::maximum_number_of_attachments()
{
	if (agent_->maximum_number_of_attachments() > static_cast<physicore::index_t>(std::numeric_limits<int>::max()))
		throw std::out_of_range("PhysiCore mechanics property exceeds PhysiCell integer range");
	return static_cast<int>(agent_->maximum_number_of_attachments());
}

void physicore_core_entity::set_maximum_number_of_attachments(int value)
{
	if (value < 0)
		throw std::out_of_range("Invalid PhysiCore mechanics property");
	agent_->maximum_number_of_attachments() = static_cast<physicore::index_t>(value);
}

std::vector<PhysiCell::CoreEntityPIMPL*>& physicore_core_entity::neighbors()
{
	static std::vector<PhysiCell::CoreEntityPIMPL*> result;
	result.clear();
	auto* native = static_cast<physicore::mechanics::physicell::mechanical_agent_interface*>(
		agent_);
	for (physicore::index_t index : native->neighbors())
	{
		result.push_back(implementation_.cell_at(index));
	}

	return result;
}

std::vector<std::pair<PhysiCell::CoreEntityPIMPL*, bool>>& physicore_core_entity::springs()
{
	static std::vector<std::pair<PhysiCell::CoreEntityPIMPL*, bool>> result;
	result.clear();
	auto* native = static_cast<physicore::mechanics::physicell::mechanical_agent_interface*>(
		agent_);
	for (auto&& [index, flag] : native->springs())
	{
		result.push_back({implementation_.cell_at(index), flag});
	}

	return result;
}

double& physicore_core_entity::relative_maximum_attachment_distance()
{ unavailable("PhysiCore does not expose relative maximum attachment distance"); }

double& physicore_core_entity::relative_detachment_distance()
{ unavailable("PhysiCore does not expose relative detachment distance"); }

double& physicore_core_entity::maximum_attachment_rate()
{ unavailable("PhysiCore does not expose maximum attachment rate"); }

void physicore_core_entity::update_max_cell_interaction_distance_in_voxel()
{}

void physicore_core_entity::remove_self_from_all_neighbors()
{
	if (agent_)
		unavailable("PhysiCore neighbor removal is handled by its next mechanics phase");
}

void physicore_core_entity::remove_all_spring_attachments()
{
	if (agent_)
		unavailable("PhysiCore spring removal is handled by its mechanics solver");
}

void physicore_core_entity::update_voxel_in_container()
{}

bool physicore_core_entity::assign_position(double x, double y, double z)
{
	if (get_microenvironment_interface()->simulate_2D())
		z = 0.0;
	const auto& mesh = get_microenvironment_interface()->get_mesh();
	if (!mesh.is_position_valid(x, y, z))
		return false;
	auto position = agent_->position();
	position[0] = x;
	position[1] = y;
	if (position.size() > 2)
		position[2] = z;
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
