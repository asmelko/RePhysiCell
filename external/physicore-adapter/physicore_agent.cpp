#include "physicore_agent.h"

namespace BioFVM {

std::shared_ptr<physicore_agent_container> make_physicore_agent_container(
	physicore::index_t dims, physicore::index_t substrates_count, physicore::index_t agent_types_count)
{
	auto base = std::make_unique<physicore::base_agent_data>(dims);
	auto diffusion_data = std::make_unique<physicore::reactions_diffusion::biofvm::agent_data>(
		*base, substrates_count);
	auto mechanics_data = std::make_unique<physicore::mechanics::physicell::mechanical_agent_data>(
		*base, agent_types_count, substrates_count);
	return std::make_shared<physicore_agent_container>(
		std::move(base), std::move(diffusion_data), std::move(mechanics_data),
		std::make_unique<physicore_agent_data>());
}

}
