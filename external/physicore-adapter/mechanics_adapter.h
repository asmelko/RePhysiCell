#ifndef __physicore_mechanics_adapter_h__
#define __physicore_mechanics_adapter_h__

#include <memory>

#include "../../core_interface/PhysiCell_mechanics_environment_interface.h"

namespace PhysiCell {

/**
 * @brief Create mechanics that finds neighbors and computes the forces between cells in PhysiCore.
 *
 * Everything else is done by PhysiCell, i.e., motility, interactions with the domain boundary, springs,
 * positions and custom velocity functions. It can be combined with any BioFVM implementation.
 */
std::unique_ptr<Mechanics_Environment_Interface> create_physicore_mechanics();

} // namespace PhysiCell

#endif // __physicore_mechanics_adapter_h__
