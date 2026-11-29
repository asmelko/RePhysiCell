#include "PhysiMeSS_implementation.h"
#include "PhysiMeSS_environment.h"
#include "PhysiMeSS_cell.h"
#include "PhysiMeSS_fibre.h"
#include <stdexcept>
#include <typeinfo>

using namespace PhysiCell;

PhysiMeSS_core_implementation* PhysiMeSS_core_implementation::instance = nullptr;

PhysiMeSS_core_implementation* PhysiMeSS_core_implementation::get_instance()
{
    if (!instance)
    {
        instance = new PhysiMeSS_core_implementation();
    }
    return instance;
}

Mechanics_Environment_Interface* PhysiMeSS_core_implementation::get_mechanics_environment()
{
    return &physimess_environment;
}

PhysiMeSS_CoreEntity::PhysiMeSS_CoreEntity(Cell* cell, const PhysiMeSS_CoreEntity_Parameters& parameters)
    : LegacyCoreEntity(DeferMechanicsInitialization{})
{
    if (!parameters.mechanics_factory)
    {
        throw std::invalid_argument("PhysiMeSS core entity requires a mechanics factory");
    }
    set_mechanics_agent(parameters.mechanics_factory(cell, position_vector()));
}

CoreEntity* PhysiMeSS_core_implementation::create_core_entity(Cell* pCell, const CoreEntityParameters& parameters)
{
    if (const auto* physimess_parameters = dynamic_cast<const PhysiMeSS_CoreEntity_Parameters*>(&parameters))
    {
        return new PhysiMeSS_CoreEntity(pCell, *physimess_parameters);
    }
    if (typeid(parameters) == typeid(CoreEntityParameters))
    {
        return new PhysiMeSS_CoreEntity(pCell, PhysiMeSS_CoreEntity_Parameters());
    }
    throw std::invalid_argument("PhysiMeSS core does not support these core entity parameters");
}
