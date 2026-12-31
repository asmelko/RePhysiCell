#include "physicore_implementation.h"

#include <stdexcept>
#include <typeinfo>

#include "../../core/PhysiCell_main_mechanics_environment.h"
#include "microenvironment_adapter.h"
#include "physicore_core_entity.h"

namespace BioFVM {

physicore_implementation::physicore_implementation()
	: CoreImplementation(std::make_unique<PhysiCell::MainMechanicsEnvironment>()),
	  microenvironment_(std::make_unique<physicore_microenvironment_adapter>(cells_))
{}

physicore_implementation::~physicore_implementation() = default;

Microenvironment_Interface* physicore_implementation::get_microenvironment() { return microenvironment_.get(); }

PhysiCell::CoreEntity* physicore_implementation::create_core_entity(PhysiCell::Cell*,
	const PhysiCell::CoreEntityParameters& parameters)
{
	if (typeid(parameters) != typeid(PhysiCell::CoreEntityParameters))
		throw std::invalid_argument("PhysiCore does not support these core entity parameters");
	if (!microenvironment_->get_physicore_microenvironment())
		throw std::logic_error("The PhysiCore microenvironment must be configured before creating agents");
	return new physicore_core_entity(*microenvironment_);
}

std::vector<PhysiCell::Cell*>* physicore_implementation::get_all_cells() { return &cells_; }

} // namespace BioFVM
