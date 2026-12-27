#include "PhysiCell_main_core_entity.h"

#include "../BioFVM/BioFVM_basic_agent.h"

namespace PhysiCell {

MainCoreEntity::MainCoreEntity()
	: basic_agent_(std::unique_ptr<BioFVM::Basic_Agent>(new BioFVM::Basic_Agent(position_)))
{}

MainCoreEntity::~MainCoreEntity() = default;

} // namespace PhysiCell
