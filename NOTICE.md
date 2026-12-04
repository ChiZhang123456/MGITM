# Sources and notices

MGITM.jl is a Julia port of the Mars configuration of the Global Ionosphere Thermosphere Model. The implementation adapts the upstream numerical methods, Mars physics routines and input tables. The Julia package, Windows drivers and regression comparisons are maintained in this repository. The reference runs pin M-GITM at `278544ca392c4498e0c195765399ea4fde77b1a5`. [Upstream M-GITM](https://github.com/dpawlows/MGITM/tree/278544ca392c4498e0c195765399ea4fde77b1a5) · [Reference build and dependency revisions](reference/README.md)

The upstream repository contains two notices. Its `LICENSE.txt` credits the Regents of the University of Michigan and states the Apache License, Version 2.0. Its separate `Copyright` file gives a 2006 single-user, noncommercial education and research notice with restrictions on copying, redistribution and modification. Both notices are preserved verbatim. The complete Apache 2.0 text accompanies them. [Upstream license notice](reference/UPSTREAM_LICENSE.txt) · [Upstream copyright notice](reference/UPSTREAM_COPYRIGHT.txt) · [Apache License 2.0](reference/APACHE-2.0.txt)

## Scientific attribution

- Bougher et al. (2015) describe the original M-GITM equations and parameterizations and their application to solar cycle, seasonal and diurnal variations of the upper atmosphere of Mars. [Model paper](https://doi.org/10.1002/2014JE004715)
- The Mars daily solar spectral irradiance is the FISM-M product supplied with the pinned upstream model. Credit Thiemann et al. (2017) when using this forcing. [FISM-M paper](https://doi.org/10.1002/2016JA023512) · [Spectral file provenance](data/physical_inputs/README.md)
- The CO₂ 15 μm non-LTE radiative scheme and spectroscopy are credited by the upstream code to Miguel Ángel López-Valverde and IAA/CSIC. [Spectroscopy inputs and checksums](data/physical_inputs/nlte/README.md)
- Mars atmospheric profiles and surface maps are bundled from the upstream `srcData` directory. Input-specific citations, file identities and checksums are recorded beside the data. [Cold-start input provenance](data/initialization/README.md) · [Radiative coefficients](data/physical_inputs/README.md)
