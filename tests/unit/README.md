# Perform unit tests
```
$ make
$ ./unit_tests 
>>>>>>>>>  Unit tests
...
```

The CMake PhysiCore adapter integration test can be built and run separately:

```
cmake --build build --target physicore_adapter_test
./build/external/physicore-adapter/physicore_adapter_test config/PhysiCell_settings.xml
```

The adapter uses the configured PhysiCore diffusion timestep; a different
`simulate_time_step` argument is rejected. Gradient-vector access and per-agent
secretion/uptake simulation are not supported by this adapter.

The current PhysiCore release does not expose the separate mechanics phases
needed by PhysiCell. Core entity creation and the mechanics environment
therefore fail explicitly until a compatible release is available. The
standalone PhysiCore entity, combined agent container, and mechanics environment
adapter are scaffolding. The mechanics adapter can wrap an already connected
native environment, but the released library cannot create one through the
factory. Neighbor/spring mapping and mechanics scheduling are not yet integrated.
`physicore_core_entity` is backed by `physicore_agent`, created from the
`physicore_agent_container` owned by `physicore_implementation`. Both
`physicore_adapter.cpp` and `physicore_mechanics_adapter.cpp` therefore
require a mechanics library exporting the agent (and, for the latter, the
environment) symbols; the currently configured release cannot link them.
