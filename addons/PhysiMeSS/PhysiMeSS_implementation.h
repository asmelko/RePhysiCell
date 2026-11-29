#ifndef __PhysiMeSS_implementation_h__
#define __PhysiMeSS_implementation_h__

#include "../../core_interface/PhysiCell_core_implementation.h"
#include "../../core_interface/PhysiCell_legacy_core_entity.h"
#include "PhysiMeSS_agent.h"

#include <memory>
#include <type_traits>

class PhysiMeSS_Environment;

/**
 * @brief PhysiMeSS-specific options for constructing a core entity.
 *
 * The mechanics constructor must not access the owning Cell's members: the
 * Cell is still being constructed when the core entity is created.
 */
struct PhysiMeSS_CoreEntity_Parameters : PhysiCell::CoreEntityParameters
{
    using MechanicsFactory = std::unique_ptr<PhysiMeSS_Agent> (*)(PhysiCell::Cell*, std::vector<double>&);

    template <typename Agent>
    static std::unique_ptr<PhysiMeSS_Agent> make_agent(PhysiCell::Cell* cell, std::vector<double>& position)
    {
        static_assert(std::is_base_of<PhysiMeSS_Agent, Agent>::value, "Agent must derive from PhysiMeSS_Agent");
        return std::unique_ptr<PhysiMeSS_Agent>(new Agent(cell, position));
    }

    explicit PhysiMeSS_CoreEntity_Parameters(MechanicsFactory factory = &make_agent<PhysiMeSS_Agent>)
        : mechanics_factory(factory) {}

    MechanicsFactory mechanics_factory;
};

class PhysiMeSS_CoreEntity : public PhysiCell::LegacyCoreEntity
{
public:
    PhysiMeSS_CoreEntity(PhysiCell::Cell* cell, const PhysiMeSS_CoreEntity_Parameters& parameters);
};

/**
 * @brief Core implementation factory for PhysiMeSS.
 *
 * Reuses the legacy BioFVM parts and instantiates PhysiMeSS-specific
 * mechanics environment and agent types.
 */
class PhysiMeSS_core_implementation : public PhysiCell::LegacyCoreImplementation
{
public:
    static PhysiMeSS_core_implementation* get_instance();

    PhysiCell::Mechanics_Environment_Interface* get_mechanics_environment() override;
    PhysiCell::CoreEntity* create_core_entity(PhysiCell::Cell* pCell,
        const PhysiCell::CoreEntityParameters& parameters = PhysiCell::CoreEntityParameters()) override;

private:
    PhysiMeSS_core_implementation() = default;
    static PhysiMeSS_core_implementation* instance;
};

#endif // __PhysiMeSS_implementation_h__
