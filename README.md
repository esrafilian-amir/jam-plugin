# jam-plugin
Source code for the OpenSim-JAM plugin, which lets the OpenSim GUI load and visualize models with the JAM contact components.

## Components

| Class | Origin |
|---|---|
| `Smith2018ArticularContactForce`, `Smith2018ContactMesh` | original OpenSim-JAM contact model |
| `Esrafilian2027ArticularContactForce`, `Esrafilian2027ContactMesh`, `Esrafilian2027BeamMeniscus` (and `Esrafilian2027DistanceField`, used by the mesh) | copied from [EMG-Assisted-COMAK-V2](https://github.com/esrafilian-amir/EMG-Assisted-COMAK-V2), `OpenSim/Simulation/Model`, commit `285cb0e6b` |

The Esrafilian2027 files are copies: when the contact model changes in EMG-Assisted-COMAK-V2, copy the four
`Esrafilian2027*.h/.cpp` pairs again. The only changes to the copies are the export macro (`OSIMPLUGIN_API` in
place of `OSIMSIMULATION_API`, from `osimPluginDLL.h`) and full include paths for the OpenSim headers.

## Build (OpenSim 4.6 GUI, Windows)

    cmake -S . -B build -G "Visual Studio 17 2022" -A x64 -DOPENSIM_INSTALL_DIR="C:/OpenSim 4.6"
    cmake --build build --config Release

`OPENSIM_INSTALL_DIR` is the folder of the OpenSim GUI installation (the one with `cmake/OpenSimConfig.cmake`).
The plugin must be built with the same Visual Studio version and against the same OpenSim version as the GUI.

## Use in the GUI

Copy `build/Release/osimJAMPlugin.dll` to the `plugins` folder of the OpenSim installation (replacing the older
`osimJAMPlugin.dll` there) and restart the GUI, which loads the libraries in that folder at start-up.
