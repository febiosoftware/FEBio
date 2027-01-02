# Fluid library

Coefficient files for the FEBio thermo-fluid elastic material `Helmholtz`.
Each file holds a multiparameter Helmholtz equation of state and, where available, reference correlations for viscosity and thermal conductivity.
The files are in SI units; FEBio converts them to the model's units.

| File | Fluid | Equation of state | Viscosity | Thermal conductivity | Range |
|---|---|---|---|---|---|
| nitrogen_helmholtz.xml | N2 | Span et al., J. Phys. Chem. Ref. Data 29:1361 (2000) | Lemmon and Jacobsen, Int. J. Thermophys. 25:21 (2004) | Lemmon and Jacobsen (2004) | 63.151-2000 K, up to 2.2 GPa |
| carbon_dioxide_helmholtz.xml | CO2 | Span and Wagner, J. Phys. Chem. Ref. Data 25:1509 (1996) | Laesecke and Muzny, J. Phys. Chem. Ref. Data 46:013107 (2017) | Huber et al., J. Phys. Chem. Ref. Data 45:013102 (2016) | 216.592-2000 K, up to 800 MPa |
| oxygen_helmholtz.xml | O2 | Schmidt and Wagner, Fluid Phase Equilib. 19:175 (1985) | Lemmon and Jacobsen, Int. J. Thermophys. 25:21 (2004) | Lemmon and Jacobsen (2004) | 54.361-2000 K, up to 80 MPa |
| water_helmholtz.xml | H2O | IAPWS-95: Wagner and Pruss, J. Phys. Chem. Ref. Data 31:387 (2002) | IAPWS 2008: Huber et al., J. Phys. Chem. Ref. Data 38:101 (2009) | IAPWS 2011: Huber et al., J. Phys. Chem. Ref. Data 41:033102 (2012) | 273.16-2000 K, up to 1 GPa |

The water file holds the IAPWS-95 equation of state; its transport section selects the IAPWS formulations of the viscosity and conductivity (`<viscosity type="IAPWS-2008">`, `<conductivity type="IAPWS-2011">`), which are built into FEBio and use the thermodynamic quantities of the file's equation of state.

The same files are in the FEBio Studio repository (fluids/); keep the two copies identical.

## Verification
The equations of state were checked against the NIST Chemistry Webbook (density, c_v, c_p, speed of sound) over liquid, gas, near-critical and supercritical states: relative differences are about 1e-11 for N2, O2 and water, and 1e-9 for CO2.
The transport properties match NIST/REFPROP to about 2e-5 (the CO2 viscosity to 4e-5 at high density; the O2 viscosity to 1e-9, and the water viscosity and conductivity to 2e-8 and 2e-7).
The conductivity includes the Olchowy-Sengers critical enhancement with the limits REFPROP applies (`<refprop_limits>1</refprop_limits>`).

## Use in FEBio Studio
Choose the fluid in the `coefficient file` field of the `Helmholtz` material.
FEBio Studio then sets the referential density of the thermo-fluid, and `mu` and `Kr` when the `Helmholtz viscosity` and `Helmholtz thermal conductivity` properties are used.
These values are recomputed when the fluid file, the `phase`, the referential temperature or pressure in Globals, or the unit system changes.
When the model is exported or run, the fluid file is copied next to the .feb file.

FEBio Studio looks for fluid files in this folder and in a per-user folder, which is the place for fluids you add yourself:

- macOS: `~/Library/Application Support/FEBio Studio/fluids`
- Windows: `%LOCALAPPDATA%\FEBio Studio\fluids`
- Linux: `~/.local/share/FEBio Studio/fluids`

## Use in FEBio
```xml
<elastic type="Helmholtz"><coefficients>nitrogen_helmholtz.xml</coefficients></elastic>
```
FEBio looks for the file next to the .feb file, then in the working directory, then in the folders given by `<data_folder>` in the FEBio configuration file, then in this folder of an installation (`fluids` next to the `bin` folder, or `Contents/Resources/fluids` in the macOS application bundle), then in the folders listed in the environment variable `FEBIO_DATA_PATH`.

## License
The coefficients were converted from the CoolProp fluid library (http://www.coolprop.org), which is distributed under the MIT license, and checked against the original publications and NIST data.
