# Clouds come first, then young groups, then what the groups do to the gas

ADR 0006 has young groups born from molecular gas, while H II regions, superbubbles, supernova remnants and pillars are made by young groups and are part of the same medium. Read carelessly that is a circle: stars need the gas, and the gas needs the stars. It is broken by order. The galaxy seed alone gives the molecular clouds and, inside them, the filaments and prestellar cores. The clouds give the young groups. The groups' massive stars give the H II regions, superbubbles, remnants and pillars, and those reshape the rest of the medium. Each step reads only earlier ones: nothing about a cloud, a filament or a core may depend on a group or on anything a group made.

Clouds are drawn in 500 pc tiles, each from the seed and its own place, and each cloud draws its groups from the seed and its own id. So a tile's groups are the same whichever query asks first, and need neither the rest of the galaxy nor a built medium. `medium::clouds::formation` is the only way through from the medium to the groups.

## Considered Options

- **Draw groups and gas together until they agree** (iterating feedback): rejected. It would tie every query to the whole galaxy, and a snapshot of today's gas cannot say what the gas was when a 20 Myr old group formed.
- **Let feedback clear the birth cloud of groups that have been out for a few Myr**: not done yet, not ruled out. It fits the order (the clearing would be another downstream body, like a bubble's shell), but needs a mass-conserving cavity in the cloud hierarchy. Until then a bubble reshapes its cloud's filaments and cores but leaves the turbulent gas between them.
- **Give groups older than 3 Myr no cloud at all**, drawing them from a smooth density: rejected. They would lose the arms, bar ends and warp that the clouds carry, or need them put back by hand.

## Consequences

Groups younger than 3 Myr follow their cloud's star formation rate today, and older ones its gas over the depletion time, because its activity today says little about its past.

Near Sol every group is born in a cloud that is there: the catalogued ones, and the seeded ones below the catalogue's completeness (ADR 0002). Those hold about half the molecular gas the solar circle has on average, which is what CO finds there too, so fewer groups form near Sol than elsewhere on the circle. The rate agrees with the one counted from OB stars within 1 kpc (Quintana, Wright & Martínez García 2025).

Retuning anything about molecular clouds now moves young groups and their stars. Field stars read none of this, and `tests/field_stars.rs` holds their hashes to it.
