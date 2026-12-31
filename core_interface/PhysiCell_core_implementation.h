#ifndef __PhysiCell_core_implementation_h__
#define __PhysiCell_core_implementation_h__

#include <memory>
#include <utility>
#include <vector>

#include "PhysiCell_core_entity_interface.h"
#include "PhysiCell_mechanics_environment_interface.h"
#include "../BioFVM/BioFVM_microenvironment_interface.h"

namespace PhysiCell {

class Cell;

/**
 * @brief Abstract factory for the simulation core (BioFVM and mechanics).
 *
 * A concrete subclass is installed once at simulation startup via set_instance().
 */
class CoreImplementation
{
	static CoreImplementation*& instance()
	{ static CoreImplementation* pInstance = nullptr; return pInstance; }

	std::unique_ptr<Mechanics_Environment_Interface> mechanics_environment_;

protected:
	explicit CoreImplementation(std::unique_ptr<Mechanics_Environment_Interface> mechanics_environment)
		: mechanics_environment_(std::move(mechanics_environment))
	{}

public:
	virtual ~CoreImplementation() = default;

	/** @brief Return the single active mechanics environment. */
	Mechanics_Environment_Interface* get_mechanics_environment() { return mechanics_environment_.get(); }

	/** @brief Replace the mechanics. Call before the cell container is created, as that initializes it. */
	void set_mechanics_environment(std::unique_ptr<Mechanics_Environment_Interface> mechanics_environment)
	{ mechanics_environment_ = std::move(mechanics_environment); }

	/** @brief Return the single active microenvironment. */
	virtual BioFVM::Microenvironment_Interface* get_microenvironment() = 0;

	/** @brief Create the core entity backing a new cell; the cell takes ownership. */
	virtual CoreEntity* create_core_entity(Cell* pCell,
		const CoreEntityParameters& parameters = CoreEntityParameters()) = 0;

	/** @brief Return the implementation-owned list of all cells. */
	virtual std::vector<Cell*>* get_all_cells() = 0;

	/** @brief Return the globally installed implementation, or nullptr. */
	static CoreImplementation* get_instance() { return instance(); }

	/** @brief Install the implementation used for this simulation. */
	static void set_instance(CoreImplementation* implementation) { instance() = implementation; }
};

} // namespace PhysiCell

#endif // __PhysiCell_core_implementation_h__
