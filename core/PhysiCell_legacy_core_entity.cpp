#include "PhysiCell_legacy_core_entity.h"

#include "../BioFVM/BioFVM_basic_agent.h"
#include "../mechanics/PhysiCell_mechanics_agent.h"

#include <stdexcept>

namespace PhysiCell {

LegacyCoreEntity::LegacyCoreEntity(Cell* pCell)
	: LegacyCoreEntity(DeferMechanicsInitialization{})
{
	set_mechanics_agent(std::unique_ptr<Mechanics_Agent>(new Mechanics_Agent(pCell, position_)));
}

LegacyCoreEntity::LegacyCoreEntity(DeferMechanicsInitialization)
	: basic_agent_(std::unique_ptr<BioFVM::Basic_Agent>(new BioFVM::Basic_Agent(position_)))
{}

LegacyCoreEntity::~LegacyCoreEntity() = default;

Mechanics_Agent_Interface* LegacyCoreEntity::get_mechanics_implementation()
{
	return mechanics_agent_.get();
}

void LegacyCoreEntity::set_mechanics_agent(std::unique_ptr<Mechanics_Agent> mechanics_agent)
{
	if (mechanics_agent_)
	{
		throw std::invalid_argument("Mechanics agent must not be already set");
	}
	mechanics_agent_ = std::move(mechanics_agent);
}

} // namespace PhysiCell
