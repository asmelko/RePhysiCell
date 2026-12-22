#ifndef __physicore_implementation_h__
#define __physicore_implementation_h__

#include "../../core_interface/PhysiCell_core_implementation.h"

#include <memory>

namespace BioFVM {

class physicore_agent_container;
class physicore_core_entity;
class physicore_mechanics_environment_adapter;
class physicore_microenvironment_adapter;

class physicore_implementation : public PhysiCell::CoreImplementation
{
    friend class physicore_core_entity;

    // Declared before the microenvironment, which keeps a reference to it.
    std::vector<PhysiCell::Cell*> cells_;
    std::unique_ptr<physicore_microenvironment_adapter> microenvironment_;
    std::shared_ptr<physicore_agent_container> agents_;
    std::size_t agent_types_count_ = 0;
    std::unique_ptr<physicore_mechanics_environment_adapter> mechanics_adapter_;
public:
    physicore_implementation();
    ~physicore_implementation() override;

    /**
     * @brief Return the shared diffusion and mechanics agent container.
     *
     * The container is created on first use and installed into the configured PhysiCore
     * microenvironment, so the microenvironment must be configured before the call.
     */
    std::shared_ptr<physicore_agent_container> agents();

    Microenvironment_Interface* get_microenvironment() override;
    PhysiCell::Mechanics_Environment_Interface* get_mechanics_environment() override;
    PhysiCell::CoreEntity* create_core_entity(PhysiCell::Cell* cell,
        const PhysiCell::CoreEntityParameters& parameters = PhysiCell::CoreEntityParameters()) override;
    std::vector<PhysiCell::Cell*>* get_all_cells() override;

    /**
     * @brief Return the cell backed by the PhysiCore agent at the given container index.
     *
     * Cells and PhysiCore agents are created and removed in lockstep (append, swap with last and pop),
     * so cells_[i] always owns the agent at index i.
     */
    PhysiCell::Cell* cell_at(std::size_t agent_index) const;
};

} // namespace BioFVM

#endif
