# Proposed XML schema reference -- Magnetism

This document describes proposed additions to MJCF. The MuJoCo site defines the magnet geometry.

## XML schema

This implementation targets MuJoCo 4.1.0, branch `magnetism_trial_1`. The site defines the shape and local frame. A permanent magnet can use one site-centred dipole, a cylindrical array of dipoles, or the exact field of a uniformly magnetised cylinder or sphere.

- `mujoco/magnetism` (optional)
  - `permanent` (repeatable): `name`, `site`, `magnetization`, `fieldmodel`, `axialpoints`, `ringpoints`

The material, winding, current-drive and derivative options in the future proposal below describe later work.

A thin winding uses `<solenoid name="coil" site="winding" turns="100"/>` and
`<actuator><current name="amps" solenoid="coil" ctrlrange="-1 1"/></actuator>`.
Set the scalar control in amperes. Alternatively specify a fixed `current` on the
winding. The cylinder field uses equivalent magnetisation $M_z=NI/(2h)$.
The ideal current drive has no electrical time constant or back-EMF.

Passive iron uses `<ferromagnet name="core" site="core_site" relativepermeability="500"/>`.
Choose either relative permeability or susceptibility. Each part samples the sum of the
prescribed source fields at its site centre and responds with a reversible induced moment.
For each local principal axis, $m_i=V\chi B_i/[\mu_0(1+N_i\chi)]$. The default factors
are those of a uniform sphere or the central demagnetising field of a uniformly magnetised
cylinder. Supply three `demagfactors` to override them. The energy is $-\mathbf m\cdot
\mathbf B/2$. The approximation treats inclusions independently and omits mutual iron
induction, saturation, hysteresis and eddy currents.

### Attribute types

`string`, `int` and `real` denote scalar values. A number in parentheses specifies the length of an array. Brackets list the accepted keywords. A quoted value gives the internal default. An attribute marked **required** must be supplied. An attribute marked **optional** has no fixed internal default. Its description gives any inheritance, automatic selection or conditional requirement. [MuJoCo XML Reference](https://mujoco.readthedocs.io/en/stable/XMLreference.html#attribute-types)

## MJCF Reference

### magnetism

This optional group contains permanent magnets. The engine evaluates the analytical spatial gradient of the selected field.

#### magnetism/permanent

This element defines a uniformly magnetised object. The initial shapes are cylinder and sphere.

**name**: string, required

Unique name of the permanent magnet within the magnetism block.

**site**: string, required

Name of the site to which this object is attached. When the site is inside a worldbody `replicate`, its unsuffixed name applies this declaration to every copy. Magnet names receive the same suffixes as their sites. An explicit suffixed site name selects that copy. Its parent body receives the magnetic wrench.

**magnetization**: real(3), required

Uniform magnetisation vector in A/m, expressed in the site frame. Its magnitude sets the magnetic moment per unit volume and its direction sets the polarity. Inferring magnetisation from a measured pole-face field requires the magnet geometry and measurement position.

**fieldmodel**: `dipole` (default), `dipolearray`, or `finite`

A dipole uses one point at the site centre. A cylinder or sphere site supplies its volume. A dipole array requires a cylinder site. Both representations use the same points and moments to produce fields and receive loads. Magnetic point positions are independent of collision geometry.

On a sphere site of radius $R$, `fieldmodel="finite"` uses the exact uniformly magnetised sphere field. Inside, $\mathbf B=2\mu_0\mathbf M/3$ and its Cartesian Jacobian is zero, including at the centre. Outside, the exact field and Jacobian are those of a centred dipole with $\mathbf m=(4\pi R^3/3)\mathbf M$. Writing $r=\|\mathbf x\|$, $\mathbf n=\mathbf x/r$, and $q=\mathbf m\cdot\mathbf n$, the exterior Jacobian is $G_{ij}=3\mu_0[m_i n_j+n_i m_j+q(\delta_{ij}-5n_i n_j)]/(4\pi r^4)$. The ideal surface has distinct one-sided limits in general. Place probes on either side of it.

The sphere receives its wrench at its centre with this total moment. For a finite cylinder or solenoid paired with a sphere, the engine uses the cylinder field and Jacobian at the sphere centre and applies the reciprocal reaction. Sphere–sphere pairs use the branch’s symmetric pair energy with one centre sample per sphere. The two directional evaluations agree for separated spheres. A finite sphere takes no axial or ring quadrature parameters.

On a cylinder site, the `finite` model takes uniform site-local magnetisation `Mx My Mz` in A/m. Axial and transverse components superpose (Caciagli et al., Eq. 21 for the transverse field). Transverse magnetisation also requires a one-sided field value at the end faces. The source field uses the longitudinal solution of Caciagli et al. (2018), Section 3, Eqs. (3)–(6), DOI 10.1016/j.jmmm.2018.02.003. The engine evaluates the two cylinder ends using the same $P_1$ and $P_2$ functions as the Mathematica derivation. The Cartesian gradient includes the azimuthal basis derivative $B_\rho/\rho$ and its regular on-axis limit. For a dipole or dipole-array partner, the finite cylinder supplies the field and analytical spatial gradient at each partner point. Its reaction includes the force moment arm. For two finite cylinders, the pair energy is the average of the two directional volume-quadrature estimates. Their fields are analytical; the integrated wrench depends on the receiving quadrature resolution. The ideal sidewall has two one-sided field limits, and its sharp rims are singular. Keep receiver points off these surfaces.

```xml
<permanent name="rod" site="rod_core" magnetization="0 0 -1.154e6"
           fieldmodel="finite" axialpoints="2" ringpoints="3"/>
```

**axialpoints**: integer, at least 2, default 2 for an array

The cylinder half-length is the second site size. Axial slices follow Gauss–Legendre nodes over the full length. For two slices, the local heights are ±half-length/√3, each carrying half the total moment.

**ringpoints**: integer, 0 or at least 3, default 3 for an array

Zero places one dipole on the axis in each slice. A positive count places equally spaced points on one ring of radius R/√2, with the first point along local +x. Each point receives an equal share of its slice moment. The total moment is the magnetic volume times the site-local magnetisation. Increasing the count refines angular sampling on that single radius. Both count attributes apply to dipole arrays and to the receiving quadrature of finite–finite pairs.

| axialpoints | ringpoints | layout | elementary dipoles |
|---|---|---|---:|
| 2 | 0 | two on-axis samples | 2 |
| 2 | 3 | two triangular rings | 6 |
| 3 | 6 | three hexagonal rings | 18 |

Each unordered pair of points on different rigid assemblies contributes one interaction energy. The engine applies equal and opposite forces at the two sample positions and accounts for their separation in the reaction torque. An exact coincidence between interacting dipoles is singular. Near contact, validate the force and its sensitivity to rotation against a reference for the physical geometry. Rotation about the cylinder axis can expose angular sampling error.

## Solenoid and soft-iron examples

Open these XMLs in the branch build of `simulate`. All four use the implicit integrator.

| File | What to observe |
| --- | --- |
| `solenoid_bell.xml` | Set `coil_amps` to 2 A to strike the gong, then set it to zero to release. Repeat the current pulse for successive strikes. |
| `magnet_iron.xml` | An obliquely magnetised finite cylinder attracts a guided iron bead from rest. |
| `fridge_iron_latch.xml` | Select the `ajar` keyframe. The door magnets attract the two passive iron inserts in the cabinet and pull the door closed. |
| `captive_solenoid.xml` | Vary `coil_amps` and observe the bounded stroke and spring return. Reversing current gives the same attraction. |

## Example model

This example contains three permanent magnets resting on a horizontal plane. Each is free to translate and rotate in three dimensions. Initially, the rod stands on one end and the two discs lie flat. All three are magnetised along their cylinder axes, initially pointing upwards.

| Name | Geometry (diameter × full height) | Magnet type and properties |
|---|---|---|
| `rod` | Cylindrical rod, 8 × 20 mm. Magnetic site 7.8 × 19.8 mm. | Permanent NdFeB, N52. Magnetisation 1.154 × 10⁶ A/m, model moment 1.09 A·m². Two axial dipoles. |
| `disc_a` | Cylindrical disc, 10 × 3 mm. Magnetic site 9.8 × 2.8 mm. | Permanent NdFeB, N52. Magnetisation 1.095 × 10⁶ A/m, model moment 0.231 A·m². Two axial slices with six dipoles per ring. |
| `disc_b` | Cylindrical disc, 10 × 3 mm. Magnetic site 9.8 × 2.8 mm. | Permanent NdFeB, N52. Magnetisation 1.095 × 10⁶ A/m, model moment 0.231 A·m². One centred dipole. |

**Disc calibration.** Patel Magnets’ test report for the 10 × 3 mm N52 disc gives average surface readings of 3519 G and 3563 G on the two poles. The report specifies maximum surface readings and gives no probe position or gap. For this estimate, assume their mean approximates the axial field at the centre of a pole face, at zero gap. [Patel Magnets test report](https://patelmagnets.com/wp-content/uploads/2025/03/10-x-3mm-N52-TEST-REPORT.pdf)

For a uniformly magnetised cylinder of radius $R=0.005$ m and full thickness $L=0.003$ m, the finite-cylinder field gives the following conversion. [Axial field equation](https://www.supermagnete.cz/eng/faq/How-do-you-calculate-the-magnetic-flux-density)

1. Surface field $B_s=(3519+3563)/2=3541$ G $=0.3541$ T.
2. Magnetic moment $m=2\pi R^2 B_s\sqrt{R^2+L^2}/\mu_0\approx0.258$ A·m².
3. Magnetisation $M=m/(\pi R^2 L)\approx1.095\times10^6$ A/m along site-local $+z$.

The XML applies this magnetisation to the inset 9.8 × 2.8 mm disc site, giving a model moment of 0.231 A·m². The 8 × 20 mm rod uses a separate N52 grade estimate from nominal remanence, $M=B_r/\mu_0$ with $B_r=1.45$ T. [Arnold N52 datasheet, p. 11](https://www.arnoldmagnetics.com/wp-content/uploads/2019/06/Arnold-Neo-Catalog.pdf#page=11)

```xml
<mujoco model="magnetic_objects">
  <option integrator="implicit" timestep="0.00001"/>
  <worldbody>
    <geom name="ground" type="plane" size="0.20 0.15 0.01"/>

    <body name="rod_body" pos="-0.030 0 0.0100">
      <freejoint/>
      <geom name="rod" type="cylinder" size="0.0040 0.0100" density="7700"/>
      <site name="rod_core" type="cylinder" size="0.0039 0.0099"/>
    </body>
    <body name="disc_a_body" pos="0 0 0.0015">
      <freejoint/>
      <geom name="disc_a" type="cylinder" size="0.0050 0.0015" density="7700"/>
      <site name="disc_a_core" type="cylinder" size="0.0049 0.0014"/>
    </body>
    <body name="disc_b_body" pos="0.030 0 0.0015">
      <freejoint/>
      <geom name="disc_b" type="cylinder" size="0.0050 0.0015" density="7700"/>
      <site name="disc_b_core" type="cylinder" size="0.0049 0.0014"/>
    </body>

  </worldbody>

  <magnetism>
    <permanent name="rod" site="rod_core" magnetization="0 0 1.154e6"
               fieldmodel="dipolearray" axialpoints="2" ringpoints="0"/>
    <permanent name="disc_a" site="disc_a_core" magnetization="0 0 1.095e6"
               fieldmodel="dipolearray" axialpoints="2" ringpoints="6"/>
    <permanent name="disc_b" site="disc_b_core" magnetization="0 0 1.095e6"
               fieldmodel="dipole"/>
  </magnetism>
</mujoco>
```

## Linux build and spin checks

Extract the source archive and enter its `mujoco` directory. The checkout includes the 4.1.0 release commit and the trial commits. With a C++ toolchain, CMake, Git, and the GLFW and OpenGL development packages installed, build the viewer from the checkout. CMake fetches additional pinned dependencies at configuration time.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DMUJOCO_BUILD_TESTS=OFF \
  -DMUJOCO_BUILD_EXAMPLES=OFF -DMUJOCO_SIMULATE_USE_SYSTEM_GLFW=ON
cmake --build build --target simulate -j4
./build/bin/simulate model/magnetism/off_axis_spin.xml
```

The eight migrated scenes retain their archived implicit or RK4 settings. The collision example starts from its archived `scn2` keyframe positions to avoid the coincident centres in its original default pose. Both spin checks use `implicit`, zero gravity, free bodies, a 100 µs timestep, and initially separated geometries.

- `coaxial_spin.xml`: two coaxial arrays repel. Both bodies should translate along the axis with negligible spin.
- `off_axis_spin.xml`: a tilted dipole and a cylindrical array develop spin and orbital angular momentum. Check the sum about the common centre of mass.

For an axial force reference, consider the 7.8 × 19.8 mm magnetic cylinder in the off-axis scene with a point receiver moved to its axis. The two-slice, three-point ring array underestimates force magnitude by 0.072% at 80 mm centre distance, 3.16% at 30 mm, and 26.6% at 15 mm, relative to the analytical axial finite-cylinder result. These are configuration-specific errors. The analytical field serves as an external validation reference.

## Future proposal

### Derivative options for magnetism

This optional child of `mujoco` groups the magnetic sources. Each child element can appear multiple times. The attributes below establish derivative settings for the group. A source can override each setting independently. When a method is omitted at both levels, the evaluator uses an analytical derivative if the field and its excitation support it, otherwise it uses finite differences. An explicit analytical request requires support from the source.

**gradient**: [analytical, finite_difference], optional

Method used to compute the spatial field Jacobian $G_{ij}=\partial B_i/\partial x_j$ in T/m at fixed time and source state. The point force is $G^T\mathbf m$. The finite-difference method samples the field at equal positive and negative offsets along each world axis.

**gradientstep**: real, optional

Positive spatial offset in m for each side of a centred finite-difference stencil. If omitted at both levels, the evaluator chooses a step appropriate to the spatial scale. This attribute applies when the effective gradient method is `finite_difference`. A stencil crossing a discontinuity cannot yield a local derivative there.

**timederivative**: [analytical, finite_difference], optional

Method used to compute $\partial\mathbf B/\partial t$ in T/s at a fixed world position, expressed in world axes. Changes in source pose, current and magnetisation contribute. The rate is evaluated when requested. Magnetostatic force and torque require only the field and its spatial gradient.

For a temporal finite difference, evaluate the source’s current and previous **accepted** state at the **same world position**, then divide by elapsed simulation time. Repeated evaluations within a step must not advance the history. After initialisation or reset, the first numerical rate is unavailable until a second time sample exists.

A moving receiver samples a different quantity. If its sample velocity is $\mathbf v$, the rate along the sample in world components is $\partial_t\mathbf B+G\mathbf v$. A sensor reporting the derivative of **its own local components** must also account for its rotating axes. For a receiver rotating with angular velocity $\boldsymbol\omega$, subtract $\boldsymbol\omega\times\mathbf B$ before rotating the result into local coordinates. This distinction matters for a moving conductor in a stationary field. A field-rate method alone does not specify an eddy-current force law.

An ideal current step has no classical time derivative at the jump.

#### magnetism/ferromagnet

This element models a passive ferromagnetic part, such as an iron plunger. Its magnetic moment is induced by the internal field. It takes no control input or prescribed permanent moment. The initial shapes are cylinder and sphere.

**name**: string, required

Unique name of the ferromagnetic part within the magnetism block.

**site**: string, required

Name of the site to which this object is attached. Its parent body receives the magnetic wrench.

**susceptibility**: real, optional

Dimensionless isotropic susceptibility $\chi\geq 0$ in the reversible linear law $\mathbf M=\chi\mathbf H_{\rm int}$. The internal field includes the applied field, contributions from other sources and the part’s own demagnetising field. Specify exactly one of this attribute and `relativepermeability`.

**relativepermeability**: real, optional

Dimensionless relative permeability $\mu_r=1+\chi$, with $\mu_r\geq1$. This is an alternative way to specify the same material.

**demagfactors**: real(3), optional

Diagonal demagnetising factors in site-local principal axes for the uniform-magnetisation approximation. Each value lies in [0, 1] and the three sum to one. If omitted, the shape model supplies the factors. A sphere uses ⅓ on each axis. For a finite cylinder the effective factors depend on the approximation, aspect ratio and material.

**gradient**: [analytical, finite_difference], optional

Overrides [magnetism/gradient](#magnetism) for this source. If omitted, the parent setting applies.

**gradientstep**: real, optional

Overrides [magnetism/gradientstep](#magnetism) for this source. If omitted, the parent setting applies.

**timederivative**: [analytical, finite_difference], optional

Overrides [magnetism/timederivative](#magnetism) for this source. If omitted, the parent setting applies.

For this lumped model, the apparent susceptibility along axis $i$ is $\chi/(1+N_i\chi)$. Apply this self-field correction once. A solver resolving the internal demagnetising field directly should reject a simultaneous lumped override. For a finite cylinder the internal field varies across the sample, so a single effective tensor represents an average. [Chen, Brug and Goldfarb, *Demagnetizing Factors for Cylinders*](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=905398)

The example value `500` is illustrative. The solver determines the iron’s magnetisation as the configuration and coil current change. This first material law assumes zero remanence. Saturation, hysteresis and irreversible demagnetisation of permanent magnets would require additional material data.

#### magnetism/solenoid

This element defines a winding with a fixed or actuator-controlled current.

**name**: string, required

Unique winding name. A current actuator references the winding by this name.

**site**: string, required

Name of the site to which this object is attached. Its parent body receives the magnetic wrench.

**turns**: int, required

Positive number of winding turns. The cylindrical site sets the mean turn radius and winding length. The winding is thin and the turns are distributed uniformly along its axis.

**current**: real, optional

Fixed current in A. Positive current produces a field along site-local `+z` at the centre by the right-hand rule. If omitted, exactly one current actuator must drive this winding. A fixed-current winding cannot also have a current actuator.

**gradient**: [analytical, finite_difference], optional

Overrides [magnetism/gradient](#magnetism) for this source. If omitted, the parent setting applies.

**gradientstep**: real, optional

Overrides [magnetism/gradientstep](#magnetism) for this source. If omitted, the parent setting applies.

**timederivative**: [analytical, finite_difference], optional

Overrides [magnetism/timederivative](#magnetism) for this source. If omitted, the parent setting applies.

For a fixed 100 ampere-turn excitation, the complete magnetic declaration is `<solenoid name="coil" site="winding_site" turns="200" current="0.5"/>`. An air-core winding needs only the solenoid declaration. An iron core or a movable plunger has its own `<ferromagnet>` and site.

### actuator

#### actuator/current

This element defines an ideal current drive. Its scalar control input is the commanded current in A. The resulting magnetic interactions determine which bodies receive forces.

**name**: string, required

Actuator name used to look up its control index in `mjData.ctrl`.

**solenoid**: string, required

Name of the solenoid driven by this actuator. Each driven winding has one current source.

**ctrlrange**: real(2), optional

Lower and upper control limits in A, in increasing order. The usual MJCF control-limiting convention applies. Omitting the range leaves the ideal drive unrestricted.

For a proposed 200-turn winding, setting `ctrl[coil_drive_id] = 0.5` commands 0.5 A and produces 100 ampere-turns. A voltage-driven winding with electrical dynamics would require a separate actuator model.

## Design notes

### Comparison with jplayan’s magnetic plugin

The following plugin settings apply to induced magnets, sensor sites and wrench visualisation. [Plugin source](https://raw.githubusercontent.com/jplayan/mujoco/feature/magnetic-plugin/plugin/magnet/magnet.cc) · [PR examples and README at revision `1676c82`](https://github.com/google-deepmind/mujoco/pull/2916/files)

| Branch key | Actual use | Design implication |
|---|---|---|
| `type` | Selects the plugin role, including `induced_magnet` and `magnetometer`. | Our typed elements express the role directly. A magnetometer belongs under `<sensor>`. |
| `mu_r` | Required scalar relative permeability of the induced body. | Maps to `ferromagnet.relativepermeability`. |
| `V` | Required magnetic volume in m³. | Derive it from the magnetic site so resizing the site also updates the moment. |
| `N` | Three body-local demagnetising factors. The implementation initialises all three to zero when omitted. | Use site-local `demagfactors` with a shape-aware default. Zero factors suppress the self-field correction. |
| `vis_scale` | Display multiplier for both force and torque vectors, initialised to 0.01. | Keep arrow scaling in the viewer. Force and torque can have independent scales because their units differ. |

The plugin reports magnetometer readings in site axes. A native design could extend the existing MJCF magnetometer to sample the combined field, which would allow direct comparison with Hall-probe measurements. [Plugin source](https://raw.githubusercontent.com/jplayan/mujoco/feature/magnetic-plugin/plugin/magnet/magnet.cc) · [MuJoCo magnetometer](https://mujoco.readthedocs.io/en/stable/XMLreference.html#sensor-magnetometer)

### Refinement decisions still open

- **Radial resolution.** Additional concentric rings would refine volume sampling at close separations. The trial uses one ring per slice.

- **Conducting materials.** A future eddy-current model would need electrical `conductivity` in S/m and a specified response law for the conductor geometry. A time derivative by itself does not determine induced current, dissipation or skin depth.

## References

- [MuJoCo XML reference — sites](https://mujoco.readthedocs.io/en/stable/XMLreference.html#body-site)
- [Magpylib — magnet and current classes, local frames and SI conventions](https://magpylib.readthedocs.io/en/stable/_pages/user_guide/docs/docs_classes.html)
- [Magpylib — force and torque on distributed targets](https://magpylib.readthedocs.io/en/stable/_pages/user_guide/docs/docs_forcecomp.html)
- [Magpylib Material Response — soft-magnetic materials and demagnetisation](https://magpylib-material-response.readthedocs.io/en/stable/)