#ifndef __PhysiCell_core_entity_interface_h__
#define __PhysiCell_core_entity_interface_h__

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
    /** @brief At least two position components in 2D, or three in 3D. */
    virtual double* position() = 0;

    virtual Mechanics_Agent_Interface* get_mechanics_implementation()
    { return this; }
    virtual BioFVM::Basic_Agent_Interface* get_biofvm_implementation()
    { return this; }
};

}

#endif
