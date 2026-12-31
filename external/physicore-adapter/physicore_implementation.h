#ifndef __physicore_implementation_h__
#define __physicore_implementation_h__

#include <memory>
#include <vector>

#include "../../core_interface/PhysiCell_core_implementation.h"

namespace BioFVM {

class physicore_microenvironment_adapter;

/**
 * @brief Simulation core running diffusion, secretion and uptake in PhysiCore.
 *
 * Mechanics is selected separately, see mechanics_adapter.h. The default is the legacy one.
 */
class physicore_implementation : public PhysiCell::CoreImplementation
{
	// Declared before the microenvironment, which keeps a reference to it.
	std::vector<PhysiCell::Cell*> cells_;
	std::unique_ptr<physicore_microenvironment_adapter> microenvironment_;

public:
	physicore_implementation();
	~physicore_implementation() override;

	Microenvironment_Interface* get_microenvironment() override;
	PhysiCell::CoreEntity* create_core_entity(PhysiCell::Cell* cell,
		const PhysiCell::CoreEntityParameters& parameters = PhysiCell::CoreEntityParameters()) override;
	std::vector<PhysiCell::Cell*>* get_all_cells() override;
};

} // namespace BioFVM

#endif // __physicore_implementation_h__
