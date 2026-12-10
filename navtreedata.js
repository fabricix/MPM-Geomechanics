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
    [ "Code main features", "index.html#autotoc_md49", null ],
    [ "Manual contents", "index.html#autotoc_md50", null ],
    [ "Authors and contributors", "index.html#authors", null ],
    [ "Citation", "index.html#autotoc_md51", null ],
    [ "Theory and formulation", "theory.html", [
      [ "Introduction to the material point method", "theory.html#sec_introduction", null ],
      [ "MPM formulation", "theory.html#sec_formulation", [
        [ "Motion Equation and Weak Form", "theory.html#autotoc_md54", null ],
        [ "Linear interpolation formulation", "theory.html#sec_standard_linear", null ],
        [ "Discrete Nodal Equations of Motion", "theory.html#autotoc_md55", null ],
        [ "Grid-to-Particle Kinematics &amp; Strain Rate", "theory.html#autotoc_md56", null ],
        [ "Generalized interpolation formulation", "theory.html#sec_generalized_gimp", null ],
        [ "Explicit central difference method for time integracion", "theory.html#sec_central_diff_time_integration", null ],
        [ "Stability requirement and CFL condition", "theory.html#autotoc_md57", null ],
        [ "MPM computational cycle", "theory.html#mpm_explicit_algorithm", null ]
      ] ],
      [ "Numerical damping", "theory.html#sec_numerical_damping", [
        [ "Local damping", "theory.html#mpm_quasi_static", null ],
        [ "Kinetic damping with dynamic relaxation", "theory.html#kinetic_damping", null ]
      ] ],
      [ "Material contact formulation", "theory.html#sec_material_contact", [
        [ "Contact detection and real distance correction", "theory.html#autotoc_md61", null ],
        [ "Contact forces", "theory.html#autotoc_md62", null ]
      ] ],
      [ "Prescribed velocity condition", "theory.html#sec_prescribed_velocity_condition", [
        [ "Constant prescribed velocity", "theory.html#autotoc_md64", null ],
        [ "Reaction of the prescribed velocity", "theory.html#autotoc_md65", null ]
      ] ]
    ] ],
    [ "User guide", "user_guide.html", [
      [ "Data structure", "user_guide.html#sec_project_data_structure", null ],
      [ "Required programs", "user_guide.html#sec_required_programs", [
        [ "Windows (via Winget &amp; MSYS2)", "user_guide.html#autotoc_md68", null ],
        [ "Linux (Debian/Ubuntu via <span class=\"tt\">apt</span>)", "user_guide.html#autotoc_md69", null ],
        [ "Documentation Tools (Optional)", "user_guide.html#autotoc_md70", null ]
      ] ],
      [ "Documentation", "user_guide.html#sec_code_documentation", null ],
      [ "Build commands", "user_guide.html#sec_build_commands", [
        [ "CMake (Linux &amp; Windows MSYS2)", "user_guide.html#build_linux", null ],
        [ "Visual Studio (Windows)", "user_guide.html#build_visualstudio", [
          [ "Using the Visual Studio IDE", "user_guide.html#autotoc_md73", null ],
          [ "Using the Developer Command Prompt {sec_build_MSBuild}", "user_guide.html#autotoc_md74", null ]
        ] ],
        [ "Program execution", "user_guide.html#sec_program_execution", null ]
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
        [ "Problem Description", "verification.html#autotoc_md86", null ],
        [ "Governing Equations", "verification.html#autotoc_md87", null ]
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
"classContact.html#ac6b07691cc644aa87ae48e0b2a6ca13f",
"classNode.html#a8666ff4a58d2b5dabb5888e9d1f13e61",
"classTerrainContact.html#a5653c6a91a4f0447b2bfbd7e6d8d2e46",
"namespaceModelSetup.html#a31009b398464ca9a7a95a479ef04f236",
"structLoads_1_1PrescribedPorePressure.html#a306996afb77c490a0d9e3652b5bf2bc9"
];

var SYNCONMSG = 'click to disable panel synchronization';
var SYNCOFFMSG = 'click to enable panel synchronization';
var LISTOFALLMEMBERS = 'List of all members';