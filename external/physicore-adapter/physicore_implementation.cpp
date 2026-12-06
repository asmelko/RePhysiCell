#include "physicore_implementation.h"
#include "microenvironment_adapter.h"
#include "physicore_core_entity.h"
#include "../../core/PhysiCell_cell.h"

#include <algorithm>
#include <stdexcept>
#include <typeinfo>

namespace BioFVM {

physicore_implementation::physicore_implementation()
	: microenvironment_(std::make_unique<physicore_microenvironment_adapter>(entities_))
{}

physicore_implementation::~physicore_implementation() = default;

std::shared_ptr<physicore_agent_container> physicore_implementation::agents()
{
	auto* diffusion = microenvironment_->get_physicore_microenvironment();
	if (!diffusion)
		throw std::runtime_error("PhysiCore microenvironment must be configured before creating agents");
	if (agents_ && diffusion->agents == agents_)
		return agents_;
	if (agents_ && agents_->size() != 0)
		throw std::logic_error("Cannot replace PhysiCore containers while agents exist");

	const physicore::index_t agent_types_count =
		std::max<std::size_t>(1, PhysiCell::cell_definitions_by_index.size());
	agents_ = make_physicore_agent_container(diffusion->mesh.dims, diffusion->substrates_count, agent_types_count);
	diffusion->agents = agents_;
	return agents_;
}

Microenvironment_Interface* physicore_implementation::get_microenvironment()
{
	return microenvironment_.get();
}

PhysiCell::Mechanics_Environment_Interface* physicore_implementation::get_mechanics_environment()
{
	throw std::logic_error("PhysiCore mechanics requires a release with phased solver operations");
}

PhysiCell::CoreEntity* physicore_implementation::create_core_entity(
	PhysiCell::Cell*, const PhysiCell::CoreEntityParameters& parameters)
{
	if (typeid(parameters) != typeid(PhysiCell::CoreEntityParameters))
		throw std::invalid_argument("PhysiCore does not support these core entity parameters");
	// The mechanics environment is not available yet, so entities are not handed to PhysiCell.
	// Once it is, return new physicore_core_entity(*this) here.
	throw std::logic_error("PhysiCore core entities require a release with phased mechanics solver operations");
}

std::vector<PhysiCell::Cell*>* physicore_implementation::get_all_cells()
{
	return &cells_;
}

} // namespace BioFVM
