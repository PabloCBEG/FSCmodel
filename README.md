# FSCmodel
Fresnel Solar Collector model

Unity 2021.3 port of a MATLAB thermal and optical model of a linear Fresnel solar collector loop.
It is driven by measured plant data, and the scene animates the sun and the mirrors.

## Structure

- `FSCmodelUnity/Assets/Scripts/Simulacion.cs`: simulation loop (`FixedUpdate`, one integration step
  of `tint` = 0.25 s per call). Writes the fluid temperature at the collector outlet for every step to
  `Assets/Scripts/Prueba1.txt` (inspector field `outputFileName`; `persistentDataPath` in builds).
- `Scripts/FresnelModel/Fresnel.cs`: plant parameters, data loading (`Assets/DataFiles/datosMedidos.csv`)
  and interpolation of the measurements to the integration step.
- `Scripts/FresnelModel/FresnelSupport.cs`: solar time and position, geometric efficiency and shading,
  fluid properties, heat losses and the explicit metal/fluid temperature update.
- `Scripts/SolarMovement/`: sun and mirror animation (the component is disabled in the scene).
- `Scripts/Debugger.cs`: earlier debugging harness, fully commented out.
- `Assets/DataFiles/Factorsombra.csv`, `TactualFluido.csv`, `TactualMetal.csv`, `Porcentajetubo.csv`:
  per-step traces from the original MATLAB model, used as the reference.

## Regression test (no Unity needed)

`Tests/ModelRegression` compiles the model scripts against minimal Unity stubs and runs the full
simulation with the .NET 8 SDK. It checks the result against the MATLAB reference traces, and checks
that the run stops cleanly, contains no NaN and does not depend on the system's regional settings:

```
cd Tests/ModelRegression
dotnet run -c Release
```
