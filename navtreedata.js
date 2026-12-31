/*
 @licstart  The following is the entire license notice for the JavaScript code in this file.

 The MIT License (MIT)

 Copyright (C) 1997-2020 by Dimitri van Heesch

 Permission is hereby granted, free of charge, to any person obtaining a copy of this software
 and associated documentation files (the "Software"), to deal in the Software without restriction,
 including without limitation the rights to use, copy, modify, merge, publish, distribute,
 sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is
 furnished to do so, subject to the following conditions:

 The above copyright notice and this permission notice shall be included in all copies or
 substantial portions of the Software.

 THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING
 BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
 NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,
 DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

 @licend  The above is the entire license notice for the JavaScript code in this file
*/
var NAVTREE =
[
  [ "MPM-Geomechanics", "index.html", [
    [ "Code main features", "index.html#autotoc_md9", null ],
    [ "Manual contents", "index.html#autotoc_md10", null ],
    [ "Authors and contributors", "index.html#authors", null ],
    [ "Citation", "index.html#autotoc_md11", null ],
    [ "Theory and formulation", "theory.html", [
      [ "Introduction to the material point method", "theory.html#sec_introduction", null ],
      [ "MPM formulation", "theory.html#sec_formulation", [
        [ "Motion Equation and Weak Form", "theory.html#autotoc_md14", null ],
        [ "Linear interpolation formulation", "theory.html#sec_standard_linear", null ],
        [ "Discrete Nodal Equations of Motion", "theory.html#autotoc_md15", null ],
        [ "Grid-to-Particle Kinematics &amp; Strain Rate", "theory.html#autotoc_md16", null ],
        [ "Generalized interpolation formulation", "theory.html#sec_generalized_gimp", null ],
        [ "Explicit central difference method for time integracion", "theory.html#sec_central_diff_time_integration", null ],
        [ "Stability requirement and CFL condition", "theory.html#autotoc_md17", null ],
        [ "MPM computational cycle", "theory.html#mpm_explicit_algorithm", null ],
        [ "Non-uniform Eulerian mesh", "theory.html#sec-non-uniform-eulerian-mesh", [
          [ "Refinement levels and transition cells", "theory.html#autotoc_md18", null ],
          [ "Independent and dependent nodes", "theory.html#autotoc_md19", null ],
          [ "GIMP interpolation across different cell sizes", "theory.html#autotoc_md20", null ],
          [ "Particle discretization and cell search", "theory.html#autotoc_md21", null ],
          [ "Boundary support", "theory.html#autotoc_md22", null ],
          [ "Nodal loads", "theory.html#autotoc_md23", null ],
          [ "Time step", "theory.html#autotoc_md24", null ],
          [ "Input definition and mesh preview", "theory.html#autotoc_md25", null ]
        ] ],
        [ "Coupled hydro-mechanical formulation", "theory.html#sec_hydro_mechanical_coupling", [
          [ "Governing balance equations", "theory.html#autotoc_md27", null ],
          [ "Interphase Darcy drag force", "theory.html#autotoc_md28", null ],
          [ "Local semi-implicit time integration", "theory.html#autotoc_md29", null ],
          [ "Critical time-step requirement in two-phase media", "theory.html#autotoc_md30", null ],
          [ "Pore-pressure projection smoothing", "theory.html#autotoc_md31", null ]
        ] ]
      ] ],
      [ "Numerical damping", "theory.html#sec_numerical_damping", [
        [ "Local damping", "theory.html#mpm_quasi_static", null ],
        [ "Kinetic damping with dynamic relaxation", "theory.html#kinetic_damping", null ]
      ] ],
      [ "Material contact formulation", "theory.html#sec_material_contact", [
        [ "Contact detection and real distance correction", "theory.html#autotoc_md35", null ],
        [ "Contact forces", "theory.html#autotoc_md36", null ]
      ] ],
      [ "Prescribed velocity condition", "theory.html#sec_prescribed_velocity_condition", [
        [ "Constant prescribed velocity", "theory.html#autotoc_md38", null ],
        [ "Reaction of the prescribed velocity", "theory.html#autotoc_md39", null ]
      ] ],
      [ "CASM critical-state constitutive model (Yu, 1998)", "theory.html#sec_casm_theory", null ]
    ] ],
    [ "User guide", "user_guide.html", [
      [ "Data structure", "user_guide.html#sec_project_data_structure", null ],
      [ "Required programs", "user_guide.html#sec_required_programs", [
        [ "Windows (via Winget &amp; MSYS2)", "user_guide.html#autotoc_md46", null ],
        [ "Linux (Debian/Ubuntu via <span class=\"tt\">apt</span>)", "user_guide.html#autotoc_md47", null ],
        [ "Documentation Tools", "user_guide.html#autotoc_md48", null ]
      ] ],
      [ "Documentation", "user_guide.html#sec_code_documentation", null ],
      [ "Build commands", "user_guide.html#sec_build_commands", [
        [ "CMake (Linux &amp; Windows MSYS2)", "user_guide.html#build_linux", null ],
        [ "Visual Studio (Windows)", "user_guide.html#build_visualstudio", [
          [ "Using the Visual Studio IDE", "user_guide.html#autotoc_md51", null ],
          [ "Using the Developer Command Prompt {sec_build_MSBuild}", "user_guide.html#autotoc_md52", null ]
        ] ]
      ] ],
      [ "Program execution", "user_guide.html#sec_program_execution", [
        [ "Configuring the number of threads", "user_guide.html#sec_thread_configuration", [
          [ "Command-line override (Linux &amp; Windows)", "user_guide.html#autotoc_md53", null ],
          [ "Environment variable (<span class=\"tt\">OMP_NUM_THREADS</span>)", "user_guide.html#autotoc_md54", null ],
          [ "Slurm / Santos Dumont HPC example", "user_guide.html#autotoc_md55", null ],
          [ "Legacy JSON configuration", "user_guide.html#autotoc_md56", null ]
        ] ]
      ] ],
      [ "Initial pore pressure configuration", "user_guide.html#sec_initial_pore_pressure", null ],
      [ "Terrain contact fixed condition", "user_guide.html#sec_terrain_contact_fixed", [
        [ "Detection distance factor", "user_guide.html#autotoc_md59", null ],
        [ "Fixed condition behavior and workflow", "user_guide.html#autotoc_md60", null ]
      ] ],
      [ "Material contact tail-weight filter", "user_guide.html#sec_material_contact_min_weight", null ],
      [ "Seismic input data configuration", "user_guide.html#sec_seismic_input", [
        [ "Supported formats", "user_guide.html#autotoc_md63", null ],
        [ "Optional JSON keys", "user_guide.html#autotoc_md64", null ],
        [ "Examples", "user_guide.html#autotoc_md65", null ],
        [ "Direction projection and 3D workflows", "user_guide.html#autotoc_md66", null ],
        [ "Velocity integration (trapezoidal rule)", "user_guide.html#autotoc_md67", null ]
      ] ],
      [ "Critical-state constitutive models: Cam-Clay", "user_guide.html#sec_cam_clay", [
        [ "Example JSON definition", "user_guide.html#autotoc_md69", null ],
        [ "CASM (Clay And Sand Model, Yu 1998)", "user_guide.html#sec_casm", [
          [ "Example JSON definitions (clay and sand)", "user_guide.html#autotoc_md70", null ]
        ] ]
      ] ],
      [ "Non-uniform Eulerian mesh (multilevel refinement)", "user_guide.html#sec_mesh_refinement", [
        [ "Input configuration (<span class=\"tt\">mesh.refinement</span>)", "user_guide.html#autotoc_md72", null ],
        [ "Distributed surface loads on refined meshes", "user_guide.html#autotoc_md73", null ],
        [ "Current requirements", "user_guide.html#autotoc_md74", null ]
      ] ],
      [ "Compiled binaries", "user_guide.html#autotoc_md76", null ],
      [ "Unit testing framework", "user_guide.html#sec_unit_testing", [
        [ "Writing a unit test", "user_guide.html#autotoc_md78", null ],
        [ "Minimal example", "user_guide.html#autotoc_md79", null ],
        [ "Building and running tests", "user_guide.html#autotoc_md80", null ],
        [ "Running via CTest", "user_guide.html#autotoc_md81", null ]
      ] ]
    ] ],
    [ "Verification problems", "verification.html", [
      [ "Material contact", "verification.html#material_contact_test", [
        [ "Block sliding on an inclined plane", "verification.html#autotoc_md83", null ],
        [ "Multi block sliding", "verification.html#autotoc_md84", null ],
        [ "Contact detection and distance correction", "verification.html#autotoc_md85", null ]
      ] ],
      [ "Base acceleration verification", "verification.html#base_acceleration_test", [
        [ "Problem Description", "verification.html#autotoc_md87", null ],
        [ "Governing Equations", "verification.html#autotoc_md88", null ]
      ] ],
      [ "1D Poroelastic consolidation column", "verification.html#poroelastic_column_test", [
        [ "Problem Description and Analytical Solution", "verification.html#autotoc_md90", null ],
        [ "Setup", "verification.html#autotoc_md91", null ],
        [ "Results", "verification.html#autotoc_md92", null ]
      ] ],
      [ "3D initial pore pressure from phreatic surfaces", "verification.html#initial_pore_pressure_3d_test", [
        [ "Problem Description and Formulation", "verification.html#autotoc_md94", null ],
        [ "Setup", "verification.html#autotoc_md95", null ],
        [ "Running the Cases", "verification.html#autotoc_md96", null ],
        [ "Alternative <span class=\"tt\">phreatic_surface</span> Definitions", "verification.html#autotoc_md97", null ],
        [ "Results and Visualization", "verification.html#autotoc_md98", null ],
        [ "Extending to a 3D Dam Break Simulation", "verification.html#autotoc_md99", null ]
      ] ]
    ] ],
    [ "Test List", "test.html", null ],
    [ "Namespaces", "namespaces.html", [
      [ "Namespace List", "namespaces.html", "namespaces_dup" ],
      [ "Namespace Members", "namespacemembers.html", [
        [ "All", "namespacemembers.html", "namespacemembers_dup" ],
        [ "Functions", "namespacemembers_func.html", "namespacemembers_func" ],
        [ "Enumerations", "namespacemembers_enum.html", null ],
        [ "Enumerator", "namespacemembers_eval.html", null ]
      ] ]
    ] ],
    [ "Classes", "annotated.html", [
      [ "Class List", "annotated.html", "annotated_dup" ],
      [ "Class Index", "classes.html", null ],
      [ "Class Hierarchy", "hierarchy.html", "hierarchy" ],
      [ "Class Members", "functions.html", [
        [ "All", "functions.html", "functions_dup" ],
        [ "Functions", "functions_func.html", "functions_func" ],
        [ "Variables", "functions_vars.html", "functions_vars" ],
        [ "Typedefs", "functions_type.html", null ],
        [ "Enumerations", "functions_enum.html", null ],
        [ "Enumerator", "functions_eval.html", null ]
      ] ]
    ] ],
    [ "Files", "files.html", [
      [ "File List", "files.html", "files_dup" ],
      [ "File Members", "globals.html", [
        [ "All", "globals.html", null ],
        [ "Functions", "globals_func.html", null ],
        [ "Typedefs", "globals_type.html", null ],
        [ "Macros", "globals_defs.html", null ]
      ] ]
    ] ]
  ] ]
];

var NAVTREEINDEX =
[
"BodyCuboid_8h.html",
"classCASM.html#a32188869e9279c68b8bec06e04003d01",
"classMPM.html#ae36354157b494af7f14274f8d9bd053c",
"classNodeMixture.html#a9f03d78b443a26e66940622961c14ce8",
"classShapeLinear.html#a612ba26abe97a3c028f956c7e1c961c2",
"namespaceIntegration.html",
"namespacemembers_func_l.html",
"structNodalPointLoad.html",
"verification.html#autotoc_md94"
];

var SYNCONMSG = 'click to disable panel synchronization';
var SYNCOFFMSG = 'click to enable panel synchronization';
var LISTOFALLMEMBERS = 'List of all members';