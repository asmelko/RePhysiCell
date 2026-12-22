#ifndef PHYSICORE_ADAPTER_AGENT_H
#define PHYSICORE_ADAPTER_AGENT_H

#include <biofvm/agent.h>
#include <common/base_agent.h>
#include <common/generic_agent_container.h>
#include <physicell/mechanical_agent.h>
#include <physicell/environment.h>
#include <biofvm/microenvironment.h>

namespace BioFVM {

struct physicore_agent_data
{
	void add() {}
	void remove_at(physicore::index_t) {}
};

class physicore_agent : public physicore::reactions_diffusion::biofvm::agent,
                        public physicore::mechanics::physicell::mechanical_agent
{
public:
	using DataType = physicore_agent_data;
	using InterfaceType = physicore_agent;
	using storage = std::tuple<
		std::unique_ptr<physicore::base_agent_data>,
		std::unique_ptr<physicore::reactions_diffusion::biofvm::agent_data>,
		std::unique_ptr<physicore::mechanics::physicell::mechanical_agent_data>,
		std::unique_ptr<physicore_agent_data>>;

	physicore_agent(physicore::index_t index, storage& data)
		: physicore::base_agent_interface(index),
		  physicore::reactions_diffusion::biofvm::agent(index, *std::get<1>(data)),
		  physicore::mechanics::physicell::mechanical_agent(index, *std::get<2>(data))
	{}

	std::span<physicore::real_t> position() override
	{ return physicore::reactions_diffusion::biofvm::agent::position(); }
};

// A class rather than an alias so that it can be forward declared by headers outside of PhysiCore's include path.
class physicore_agent_container
	: public physicore::generic_agent_and_data_container<
		  physicore::base_agent, physicore::reactions_diffusion::biofvm::agent,
		  physicore::mechanics::physicell::mechanical_agent, physicore_agent>
{
public:
	using generic_agent_and_data_container::generic_agent_and_data_container;
};

std::shared_ptr<physicore_agent_container> make_physicore_agent_container(
	physicore::index_t dims, physicore::index_t substrates_count, physicore::index_t agent_types_count);

}

#endif
