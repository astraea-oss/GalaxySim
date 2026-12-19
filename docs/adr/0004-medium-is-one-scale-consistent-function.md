# The medium is one scale-consistent continuous function

The interstellar medium is a single deterministic function of position that can be asked for density averaged over any chosen scale, down to a structure floor of 0.1 pc (0.02 pc inside molecular clouds, where filaments and prestellar cores need it), with fine structure averaging exactly to the coarse value. It is not a grid, and there is no separate detail layer near the player. Players can fly into any cloud, H II region or diffuse gas, and the sky must be right from any viewpoint, including inside a cloud. A coarse medium for the sky plus an independent detail layer would disagree about mass and extinction between the two and pop as the player approaches, and a grid at 0.1 pc over a galaxy cannot be stored.

## Considered Options

- **Coarse medium plus a separate detail layer near the player**: rejected. The two layers do not conserve mass, so columns, extinction and the sky change with distance from the viewer.
- **A voxel grid**: rejected. It is fixed-resolution and only right near where it was built (see the prior-art research: every surveyed model tabulates extinction from the Sun).

## Consequences

Scorecard columns and extinction must come out the same whatever scale they are queried at. Structure is scored statistically (density PDF and power spectrum for each gas phase), not cloud by cloud.
