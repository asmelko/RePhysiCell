#include "PhysiCell_main_core_implementation.h"
#include "PhysiCell_main_core_entity.h"

#include "../BioFVM/BioFVM_microenvironment.h"
#include "../mechanics/PhysiCell_mechanics_environment.h"

#include <stdexcept>
#include <typeinfo>

namespace PhysiCell {

BioFVM::Microenvironment_Interface* MainCoreImplementation::get_microenvironment()
{
	return &BioFVM::microenvironment;
}

Mechanics_Environment_Interface* MainCoreImplementation::get_mechanics_environment()
{
	return &mech_environment;
}

CoreEntity* MainCoreImplementation::create_core_entity(Cell* pCell, const CoreEntityParameters& parameters)
{
	if (typeid(parameters) != typeid(CoreEntityParameters))
	{
		throw std::invalid_argument("Legacy core does not support these core entity parameters");
	}
	return new MainCoreEntity(pCell);
}

std::vector<Cell*>* MainCoreImplementation::get_all_cells()
{
	return &cells_;
}

} // namespace PhysiCell
