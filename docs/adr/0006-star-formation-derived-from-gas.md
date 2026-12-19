# Star formation is derived from the gas, not fitted

Young groups form from molecular gas: their formation rate comes from the molecular clouds through a star-formation law whose depletion time rises with radius as measured (about 0.46 Gyr at 5 kpc to about 2 Gyr at 15 kpc), with the central molecular zone kept as its own special case. This replaces the fitted Elia et al. formation-rate profile, the arm boost and the central term, which become scorecard checks instead of inputs: the Elia profile, a total rate of about 1.46–2.7 M☉/yr (spanning Licquia & Newman 2015 and Elia et al.), and the arm contrast of young stars. In reality the gas is the cause of the young stellar structure, and a model that derives it stays right wherever the gas is, including near catalogued clouds and from viewpoints the fit never saw.

## Considered Options

- **Keep the fitted rate and add the gas alongside it**: rejected. Gas and young stars would disagree, and nothing would tie young groups to the clouds they are born in.
- **One fixed depletion time**: rejected. The Milky Way's molecular gas has a 2.0 kpc scale length but its star formation has 1.55 kpc, so a single depletion time cannot reproduce the Elia profile.
- **One model version for medium and switch together**: rejected. The medium ships first (v33) with the fitted rate kept, so no stars move and the medium checks are judged on their own; the switch (v34) then isolates all star movement in one reviewable step.

## Consequences

The switch moves young groups, H II regions and bright stars. Galaxy Sim is in alpha and aims for accuracy against published values, not continuity: golden hashes are a regression alarm that any version may re-baseline deliberately, and the gate is the scorecard staying inside published ranges. Rows the switch moves are judged against their published range rather than retired Python's Model 27 value; rows inside their range must stay inside, and rows outside must not move further out.
