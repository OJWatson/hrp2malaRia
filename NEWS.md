## hrp2malaRia 0.2.2

* Treatment for a non malarial fever in diseased and asymptomatic individuals is now sought with probability ft, as for susceptible and subpatent individuals and as in the pseudocode of Watson et al. 2017

## hrp2malaRia 0.2.1

* Expected EIR, without the cap of one bite per person per day, now tracked in series

## hrp2malaRia 0.2.0

* Severe immunity, with severe cases and deaths tracked in series for all ages and under 5s
* PCR 2-10 now tracked in series
* ft, rdt.det, rdt.nonadherence and microscopy.use can change over time
* New switch.threshold, switch.delay and switch.microscopy.use to switch RDTs once the annual share of clinical cases only infected with hrp2 deleted strains passes a threshold
* Bug fix for age indexing in microscopy 2-10, which also no longer counts subpatent infections
* Infection eligibility now uses current infection status and the last strain in an infection is no longer lost, as described in Watson et al. 2017

## hrp2malaRia 0.1.3

* Better NMF documentation

## hrp2malaRia 0.1.2

* Fix to hrp2_Simulation introduced during previous version

## hrp2malaRia 0.1.1

* microscopy 2-10 and PCR all ages now tracked in series
* Improved documentation and ability to run package not loaded

## hrp2malaRia 0.1.0

* Original release
