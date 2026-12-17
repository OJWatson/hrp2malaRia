## hrp2malaRia 0.2.3

* `nmf.ft.DA = FALSE` brings back the behaviour before 0.2.2, where every non malarial fever in a diseased or asymptomatic individual was tested whatever `ft`, so the earlier simulation banks can be rerun. The default (`TRUE`) keeps the 0.2.2 fix
* Bug fix for newborns, who were bitten at the rate of the person they replaced for their first 12 days
* Hosts who died within the gametocyte delay no longer contribute to the infectious reservoir
* The strain of a new infection is now drawn from the reservoir d.E + delay.mos days earlier, as described in Watson et al. 2017
* Under 5 incidence, severe cases and deaths use the same under 5 window as their denominator
* Maternal immunity is taken before dying mothers are reset
* Top fever age band is open ended, 2-10 prevalence is robust to a single 2-10 year old, and debugging browser calls are replaced by errors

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
