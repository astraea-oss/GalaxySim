# Near Sol the medium is catalogued, not seeded

Near the Sun the medium uses catalogued data: molecular clouds with measured distances and masses, the measured shell shape of the Local Bubble, and the Local Interstellar Cloud and its neighbours. Seeded molecular clouds fill in only below each catalogue's completeness limit (by distance and direction), the same rule Phase 8 uses for Gaia stars. This is a deliberate exception to "derived, not chosen": the dark lanes visible from Sol (Aquila Rift, Ophiuchus, Coalsack, Taurus) are a few specific clouds on the Local Bubble wall, which a procedural medium could only match statistically, and Phase 8's real stars would otherwise be reddened by the wrong dust.

## Considered Options

- **Procedural everywhere**: rejected. Sol would get *a* rift, not *the* Aquila Rift.
- **Merge a 3D dust map (Bayestar19, Edenhofer 2024)**: rejected. GB-sized voxel cubes are a second representation alongside the clouds of ADR 0001, are only right near Sol, and are too large to ship. Small tables derived offline from such maps are allowed: the catalogued cloud tables are our own segmentation of Edenhofer 2024 (within 1.25 kpc) and Bayestar19 (1.25–3 kpc), and the Local Bubble shell comes from O'Neill et al. 2024, itself derived from Edenhofer 2024. Only the voxels are never merged or shipped.
- **Defer to Phase 8**: rejected. The Local Bubble and nearby-rift targets should pass when the medium ships, and Phase 8 then merges stars into a medium that is already real.

## Consequences

Young groups and H II regions near catalogued clouds stay seeded, from the star-formation law applied to the real gas, until Phase 8 brings catalogued clusters and nebulae under the same completeness rule.
