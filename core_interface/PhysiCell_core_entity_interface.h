#ifndef __PhysiCell_core_entity_interface_h__
#define __PhysiCell_core_entity_interface_h__

#include <vector>

#include "../BioFVM/BioFVM_basic_agent_interface.h"
#include "../mechanics/PhysiCell_mechanics_agent_interface.h"

namespace PhysiCell
{

/**
 * @brief Construction options for a core entity.
 *
 * Implementations can derive from this type to supply their own options.
 * Parameters are used only during construction and are not retained.
 */
struct CoreEntityParameters
{
    virtual ~CoreEntityParameters() = default;
};

/**
 * @brief Everything a simulation core provides for a single cell: the BioFVM agent,
 * the mechanics agent and the single source of truth for the cell's position.
 */
class CoreEntity :  public BioFVM::Basic_Agent_Interface, public Mechanics_Agent_Interface
{
public:
    /**
     * @brief Pointer to the entity's 3 position coordinates {x, y, z}.
     *
     * The storage is owned by the implementation and may be relocated when agents
     * are added or removed, so the pointer must not be kept across those operations.
     */
    virtual double* position() = 0;

    /**
     * @brief The object implementing the mechanics interface, for implementation-specific downcasts.
     * By default it is the entity itself.
     */
    virtual Mechanics_Agent_Interface* get_mechanics_implementation()
    { return this; }
};

}

#endif
