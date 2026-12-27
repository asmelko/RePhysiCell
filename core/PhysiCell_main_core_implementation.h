#ifndef __PhysiCell_main_core_implementation_h__
#define __PhysiCell_main_core_implementation_h__

#include "../core_interface/PhysiCell_core_implementation.h"

namespace PhysiCell {

/** @brief The original (legacy) BioFVM and mechanics implementation. */
class MainCoreImplementation : public CoreImplementation
{
public:
	BioFVM::Microenvironment_Interface* get_microenvironment() override;
	Mechanics_Environment_Interface* get_mechanics_environment() override;
	CoreEntity* create_core_entity(Cell* pCell,
		const CoreEntityParameters& parameters = CoreEntityParameters()) override;
	std::vector<Cell*>* get_all_cells() override;

private:
	std::vector<Cell*> cells_;
};

} // namespace PhysiCell

#endif // __PhysiCell_main_core_implementation_h__
