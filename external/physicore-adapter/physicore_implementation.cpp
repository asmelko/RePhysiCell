#include "physicore_implementation.h"
#include "microenvironment_adapter.h"
#include "mechanics_environment_adapter.h"
#include "physicore_core_entity.h"
#include "../../core/PhysiCell_cell.h"
#include <algorithm>
#include <stdexcept>
#include <typeinfo>

namespace BioFVM {

physicore_implementation::physicore_implementation()
	: microenvironment_(std::make_unique<physicore_microenvironment_adapter>(cells_))
{}

physicore_implementation::~physicore_implementation() = default;

std::shared_ptr<physicore_agent_container> physicore_implementation::agents()
{
	auto* diffusion = microenvironment_->get_physicore_microenvironment();
	if (!diffusion)
		throw std::runtime_error("PhysiCore microenvironment must be configured before creating agents");
	const auto agent_types_count =
		static_cast<physicore::index_t>(std::max<std::size_t>(1, PhysiCell::cell_definitions_by_index.size()));
	if (agents_ && diffusion->agents == agents_ && agent_types_count_ == agent_types_count)
		return agents_;
	if (agents_ && agents_->size() != 0)
		throw std::logic_error("Cannot replace PhysiCore containers while agents exist");

	agents_ = make_physicore_agent_container(diffusion->mesh.dims, diffusion->substrates_count, agent_types_count);
	agent_types_count_ = agent_types_count;
	diffusion->agents = agents_;
	if (mechanics_adapter_)
		mechanics_adapter_->set_agents(agents_, agent_types_count);
	return agents_;
}

Microenvironment_Interface* physicore_implementation::get_microenvironment()
{
	return microenvironment_.get();
}

PhysiCell::Mechanics_Environment_Interface* physicore_implementation::get_mechanics_environment()
{
	if (mechanics_adapter_)
		return mechanics_adapter_.get();

	mechanics_adapter_ = std::make_unique<physicore_mechanics_environment_adapter>(
		*this, *microenvironment_);
	return mechanics_adapter_.get();
}

PhysiCell::CoreEntity* physicore_implementation::create_core_entity(
	PhysiCell::Cell*, const PhysiCell::CoreEntityParameters& parameters)
{
	if (typeid(parameters) != typeid(PhysiCell::CoreEntityParameters))
		throw std::invalid_argument("PhysiCore does not support these core entity parameters");
	return new physicore_core_entity(*this);
}

std::vector<PhysiCell::Cell*>* physicore_implementation::get_all_cells()
{
	return &cells_;
}

PhysiCell::Cell* physicore_implementation::cell_at(std::size_t agent_index) const
{
	if (!agents_ || agent_index >= cells_.size() || agent_index >= agents_->size())
		throw std::out_of_range("PhysiCore agent index has no PhysiCell cell");
	auto* cell = cells_[agent_index];
	auto* entity = dynamic_cast<physicore_core_entity*>(cell->get_core_entity());
	if (!entity || entity->get_physicore_agent() != agents_->get_agent_at(static_cast<physicore::index_t>(agent_index)))
		throw std::logic_error("PhysiCore agent is not owned by the PhysiCell cell at the same index");
	return cell;
}

} // namespace BioFVM
