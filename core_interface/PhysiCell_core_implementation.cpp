#include "PhysiCell_core_implementation.h"

namespace PhysiCell {

CoreImplementation* CoreImplementation::instance_ = nullptr;

CoreImplementation* CoreImplementation::get_instance()
{
	return instance_;
}

void CoreImplementation::set_instance(CoreImplementation* implementation)
{
	instance_ = implementation;
}

Mechanics_Environment_Interface* mechanics_environment_i()
{
	if (CoreImplementation::get_instance() == nullptr)
	{
		return nullptr;
	}
	return CoreImplementation::get_instance()->get_mechanics_environment();
}

} // namespace PhysiCell

namespace BioFVM {

Microenvironment_Interface* microenvironment_i()
{
	if (PhysiCell::CoreImplementation::get_instance() == nullptr)
	{
		return nullptr;
	}
	return PhysiCell::CoreImplementation::get_instance()->get_microenvironment();
}

} // namespace BioFVM
