#include "PhysiCell_legacy_core_implementation.h"
#include "PhysiCell_legacy_core_entity.h"

#include "../BioFVM/BioFVM_microenvironment.h"
#include "../mechanics/PhysiCell_mechanics_environment.h"

#include <stdexcept>
#include <typeinfo>

namespace PhysiCell {

BioFVM::Microenvironment_Interface* LegacyCoreImplementation::get_microenvironment()
{
	return &BioFVM::microenvironment;
}

Mechanics_Environment_Interface* LegacyCoreImplementation::get_mechanics_environment()
{
	return &mech_environment;
}

CoreEntity* LegacyCoreImplementation::create_core_entity(Cell* pCell, const CoreEntityParameters& parameters)
{
	if (typeid(parameters) != typeid(CoreEntityParameters))
	{
		throw std::invalid_argument("Legacy core does not support these core entity parameters");
	}
	return new LegacyCoreEntity(pCell);
}

std::vector<Cell*>* LegacyCoreImplementation::get_all_cells()
{
	return &cells_;
}

} // namespace PhysiCell
