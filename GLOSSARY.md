# Galaxy Sim

A procedural, physically grounded Milky Way: the galaxy model, its stars and their systems, as a deterministic generator for a space sandbox.

## Language

### The medium between the stars

**Interstellar medium**:
The gas and **interstellar dust** between the stars, modelled as components of the galaxy alongside its stellar components.
_Avoid_: ISM (in prose), matter, nebulosity

**Interstellar dust**:
Solid grains mixed with the gas of the **interstellar medium**, which dim and redden starlight.
_Avoid_: dust (unqualified), galactic dust

**Gas-to-dust ratio**:
The mass of gas, helium included, per unit mass of **interstellar dust**, in one **gas phase** or summed over every phase in a place (the local value, 136, is the latter); it rises outward as metallicity falls, and is highest in ionised gas and in hot disc and hot halo gas.
_Avoid_: dust-to-gas (except for its inverse), dust abundance

**Depletion**:
The share of a heavy element missing from the gas because it is locked in **interstellar dust**; stronger in denser, colder gas, so dense gas carries more dust per hydrogen atom.
_Avoid_: grain growth (for the observed quantity); **depletion time**, which is about star formation

**Extinction**:
The dimming of light by **interstellar dust** in a band, in magnitudes, following one extinction law across all wavelengths.
_Avoid_: absorption (it includes scattering), attenuation

**Reddening**:
E(B−V), the difference between the **extinction** in B and in V on the extinction law's own scale, where A_V = R_V · E(B−V). Band extinctions taken at the effective wavelengths of the Landolt B and V filters differ by under 1% from it.
_Avoid_: colour excess (in prose), E(B−V)_SFD (a map's scale, 1/0.884 of it)

**Gas arms**:
The spiral arms the gas lies on, one map shared by **molecular clouds**, the arms' **warm ionised gas**, **dust lanes** and the sources of **cosmic rays**: arms measured in the Milky Way, joined by inferred pieces where nothing is measured. The old stars' two broad arms are separate.
_Avoid_: spiral arms (unqualified, when the stars' arms differ), four-arm pattern

**Dust lane**:
A dark band of **interstellar dust** along the inner edge of a spiral arm, about 300 pc inside the arm's gas ridge.
_Avoid_: dust lane (for a **bar lane**), rift (for the nearby clouds seen from Sol)

**Debris dust**:
Dust in a debris disc around a star, left over from planet formation and seen as infrared excess.
_Avoid_: dust (unqualified), circumstellar dust

**Gas phase**:
One of the seven states the gas of the **interstellar medium** is divided into: **cold atomic gas**, **warm atomic gas**, **molecular gas**, **warm ionised gas**, **hot disc gas**, **hot halo gas** and **CO-dark gas**.
_Avoid_: ISM phase, component (for a phase)

**Atomic gas**:
Neutral hydrogen gas in a wide flat disc that flares outward; the umbrella for **cold atomic gas** and **warm atomic gas**.
_Avoid_: HI (in prose), neutral gas

**Cold atomic gas**:
The **gas phase** of clumpy neutral hydrogen at about a hundred kelvin, mixed with **warm atomic gas** in measured proportions.
_Avoid_: CNM (in prose), cold neutral medium

**Warm atomic gas**:
The **gas phase** of diffuse neutral hydrogen at several thousand kelvin.
_Avoid_: WNM (in prose), warm neutral medium

**Molecular gas**:
The **gas phase** of molecular hydrogen that shines in CO, which exists only inside **molecular clouds**.
_Avoid_: H2 (in prose), CO gas

**Molecular cloud**:
A discrete, cold, dense cloud of **molecular gas** in which young groups and **H II regions** are born.
_Avoid_: GMC, cloud (unqualified)

**Former cloud**:
A seeded **molecular cloud** near Sol that is not in the medium, because the catalogues or the local bubbles stand in its place; only the **young groups** born in it remain.
_Avoid_: dispersed cloud, ghost cloud

**Depletion time**:
How long a region's **molecular gas** would take to turn into stars at the rate it forms them; it rises outward, and the central molecular zone has its own.
_Avoid_: depletion (unqualified), gas consumption time, star-formation efficiency (for the time)

**Young group**:
A cluster or association born over the last 30 Myr at a **prestellar core** of a **molecular cloud**; it stays embedded in the cloud for 3 Myr and then drifts away.
_Avoid_: young cluster (for the whole class), nursery

**Complex**:
A seeded sphere of **cold atomic**, **warm atomic**, **warm ionised** or **CO-dark gas** that holds a share of its phase (all of it, for CO-dark gas) and splits into ever smaller clumps down to the phase's smallest turbulent scale, carrying that phase's turbulent structure.
_Avoid_: cloud (for atomic or ionised gas), clump (for the whole)

**Filament**:
A long, thin thread of dense gas inside a **molecular cloud**, about a tenth of a parsec wide, holding most of the cloud's densest gas.
_Avoid_: streamer, strand

**Prestellar core**:
A small dense clump on a **filament** that will collapse to form stars; the birthplace of a young group's stars.
_Avoid_: core (unqualified), clump, protostar

**Warm ionised gas**:
The diffuse, thick layer of ionised gas around the disc, apart from the ionised gas of **H II regions**.
_Avoid_: WIM, diffuse ionised gas

**Hot disc gas**:
The **gas phase** at about a million kelvin that lies in a thick layer around the disc.
_Avoid_: hot gas (unqualified), coronal gas

**Hot halo gas**:
The **gas phase** at about a million kelvin filling the space around the galaxy far beyond the disc; distinct from the **stellar halo**.
_Avoid_: halo (unqualified), corona, circumgalactic medium

**Central molecular zone**:
The dense, turbulent **molecular gas** within about 300 pc of the galaxy's centre, held in **molecular clouds**.
_Avoid_: CMZ (in prose), nuclear disc

**Bar length**:
How far the Galactic bar's excess of stars reaches from the centre along its long axis, about 5 kpc; distinct from how far stars trapped in bar-shaped orbits reach, which may be shorter.
_Avoid_: bar length (unqualified, when the orbit length is meant), corotation radius

**Bar lane**:
One of the two narrow lanes of gas and **interstellar dust** along the bar's leading edges, running from the bar's ends toward the **central molecular zone**.
_Avoid_: dust lane (unqualified, when the bar's is meant)

**x₁ disc**:
The tilted, elongated disc of gas around the **central molecular zone**, out to about 1.6 kpc along the bar, with a hole in its middle.
_Avoid_: bulge disc, nuclear disc

**3-kpc arms**:
The near and far arcs of gas about 3 kpc from the centre, on either side of the bar, each holding **atomic gas** and **molecular clouds**.
_Avoid_: expanding arm, 3 kpc ring

**Molecular ring**:
The ring of **molecular clouds** about 4 to 6 kpc from the centre, near the bar's ends.
_Avoid_: 5 kpc ring

**Gas warp**:
The bend of the gas disc's mid-plane in the outer galaxy, shared by every disc **gas phase** and the **interstellar dust**, with small ripples (scalloping at the edge, corrugations inside); it differs from the **stellar warp**.
_Avoid_: warp (unqualified, when the two differ)

**Galactic magnetic field**:
The magnetic field threading the galaxy's disc and halo, which steers **cosmic rays** and makes them glow in radio.
_Avoid_: magnetic field (unqualified), B-field (in prose)

**Cosmic rays**:
High-energy protons and electrons filling the galaxy, glowing in radio and gamma rays where they meet the **Galactic magnetic field**, gas and starlight.
_Avoid_: CRs (in prose), radiation (as a synonym)

**Fermi bubbles**:
The two lobes of gamma-ray-bright **cosmic rays** and hot gas reaching about 8 kpc above and below the galaxy's centre.
_Avoid_: Fermi lobes, gamma-ray bubbles

**CO-dark gas**:
The **gas phase** of molecular hydrogen whose carbon is not yet in CO, so CO emission misses it; it lies in **complexes** outside the **molecular clouds**, about 30% of the galaxy's molecular hydrogen and more in the outer galaxy.
_Avoid_: dark gas (unqualified)

**eROSITA bubbles**:
The two larger shells of X-ray-bright hot gas, about 14 kpc tall, swept up from the **hot halo gas** around the **Fermi bubbles**.
_Avoid_: X-ray bubbles, eRosita (spelling)

**Local Bubble**:
The low-density cavity around the Sun, its wall typically ~150 pc away and open toward the poles, which carries the nearby **molecular clouds**.
_Avoid_: Local Cavity, local hot bubble (for the whole cavity)

**Local Interstellar Cloud**:
The small warm cloud of **atomic gas** the Sun currently sits in, one of a handful inside the **Local Bubble**.
_Avoid_: LIC (in prose), local fluff

### Real and procedural

**Catalogued**:
Taken from an observed catalogue of real objects, such as a **catalogued** molecular cloud.
_Avoid_: real (as a label), observed

**Seeded**:
Generated procedurally from the galaxy seed, such as a **seeded** molecular cloud; seeded objects fill in only where catalogues are incomplete.
_Avoid_: procedural (as a label), fake, synthetic

### The sky

**Sky bake**:
A **visual-only** image of the whole sky as seen from one point, holding the diffuse light of unresolved stars, nebulae and **interstellar dust** in chosen bands.
_Avoid_: skybox (that is SM2's drawing of it), sky render, panorama

**Scattered starlight**:
Light from all stars and **nebulae** scattered by **interstellar dust** across the whole sky.
_Avoid_: diffuse galactic light (in prose), DGL

**Starlight grid**:
The **visual-only** 3D field of starlight intensity that heats **interstellar dust**, built once per galaxy from its own stars and young groups, with U = 1 at the Sun.
_Avoid_: ISRF grid (in prose), radiation field map

**Infrared band**:
A **sky bake** band from 3.3 to 500 µm where the light is **interstellar dust**'s own emission, heated by the **starlight grid**, rather than starlight.
_Avoid_: dust band, thermal band

**Resolved star**:
A star bright enough, as seen from the observer, to be drawn as its own point rather than folded into the **sky bake**.
_Avoid_: bright star (ambiguous with intrinsically luminous stars), point star

**Validity distance**:
How far an observer can move from where a **sky bake** was made before the sky would visibly change.
_Avoid_: re-bake radius, refresh distance

### Determinism

**Canonical**:
An output that is identical on every machine for the same seed and safe for gameplay to depend on, such as star positions or the **interstellar medium**.
_Avoid_: authoritative, deterministic (as a label)

**Visual-only**:
An output that may differ slightly between machines and that nothing **canonical** depends on, such as the sky image.
_Avoid_: cosmetic, non-canonical

### Stars

**Stellar warp**:
The bend of the stellar thin disc's mid-plane in the outer galaxy; it differs from the **gas warp**.
_Avoid_: warp (unqualified, when the two differ)

**Stellar halo**:
The galaxy's old, metal-poor star component, a near-spherical cloud of stars around the discs and bulge.
_Avoid_: halo (unqualified)

### Other galaxies

**Local Group galaxy**:
Any galaxy of the Local Group other than the Milky Way; all are **catalogued**, and the four brightest (the Magellanic Clouds, Andromeda and the Triangulum Galaxy) are also modelled in 3D.
_Avoid_: satellite (for the whole set), external galaxy

**Magellanic Stream**:
The gas trailing and linking the Magellanic Clouds, including the Bridge between them and the Leading Arm ahead of them.
_Avoid_: Magellanic gas (as a term)

**Background galaxy**:
A **seeded** galaxy beyond the Local Group that exists only in the sky.
_Avoid_: distant galaxy, field galaxy

**Extragalactic background light**:
The summed light of every galaxy beyond the Local Group. In the sky, the share not drawn as **background galaxies** is a uniform floor, so the two together keep the measured total.
_Avoid_: cosmic background (the microwave background is a different thing)

### Nebulae

**Nebula**:
Any visible cloud of gas or **interstellar dust**; an umbrella term, never a model component on its own.
_Avoid_: cloud (as a synonym)

**H II region**:
A **nebula** of gas ionised by the hot stars of a young group, glowing in emission lines.
_Avoid_: nebula (when this specific kind is meant), emission nebula

**Leak fraction**:
The share of an **H II region**'s ionising light that escapes it to ionise the **warm ionised gas** around it; a region that leaks has ionised its whole parent clump and has no **ionised rim**.
_Avoid_: escape fraction (outside citations of the observers' term), leakage (for the number)

**Nebular line**:
An emission line of ionised gas, such as Hα, [N II], [O III] or [S II], from **H II regions**, **warm ionised gas** and radiative **supernova remnants**. In the sky bake it is visual only.
_Avoid_: forbidden line (for the whole set; Hα is not one)

**Line band**:
A sky band holding one **nebular line** or doublet alone, as a narrow-band filter sees it. Broad bands also carry the lines inside their passband.

**Pillar**:
A column of cloud gas shadowed by a dense clump, pointing away from the stars of an **H II region**.
_Avoid_: elephant trunk, finger

**Ionised rim**:
The thin glowing skin on any cloud surface facing the stars of an **H II region**, where their light boils gas off.
_Avoid_: bright rim, ionisation front (for the glowing layer)

**Globule**:
Any small, dense, dark cloud; an umbrella term, never a model component on its own.
_Avoid_: clump (as a synonym)

**Cometary globule**:
A **globule** cut loose from its cloud by an **H II region**, its head toward the stars and its tail pointing away.

**Bok globule**:
An isolated **globule** far from hot stars, about 0.1 to 1 pc across and a few solar masses.

**Globulette**:
A tiny **globule** floating inside an **H II region**, far smaller than a Bok globule.

**Supernova remnant**:
The expanding shell of gas from a star's explosion, glowing until it fades into the **interstellar medium** after up to about a million years.
_Avoid_: SNR (in prose)

**Superbubble**:
A hot cavity hundreds of pc across, carved around a young group by its successive supernovae and filled with **hot disc gas**.
_Avoid_: bubble (unqualified), chimney (unless it breaks out of the disc)

**Pulsar wind nebula**:
A **nebula** of magnetised particles blown by a young, fast-spinning neutron star, usually inside its **supernova remnant**.
_Avoid_: plerion

**Reflection nebula**:
A **nebula** of **interstellar dust** visible by the light it scatters from a nearby star.
_Avoid_: blue nebula
