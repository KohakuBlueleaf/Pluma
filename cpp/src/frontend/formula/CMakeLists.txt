# frontend/formula: the cell in its mathematical form (docs/implementation/unified_cell.md 5.5).
bolt_module(frontend/formula bolt_unified bolt_geometry bolt_material bolt_scene)

bolt_folders(frontend/formula cell cell/events geometry law lines lines/content operator patches patches/shape tables)

# The property program of the reconstruction (apps/frontend/formula/properties/): identities with an exit code.
bolt_property(frontend/formula/properties patch_reconstruction bolt_frontend_formula bolt_frontend_triangles
              bolt_backend_assembly bolt_scene)

# The check of the direction tent (checks/frontend/formula/): where a patch has a square for a direction, the tent has weight one on it.
bolt_check(frontend/formula direction_tent bolt_frontend_formula bolt_frontend_triangles bolt_backend_assembly bolt_scene)
bolt_check(frontend/formula closed_loss bolt_frontend_formula bolt_frontend_triangles bolt_backend_assembly bolt_scene)
bolt_check(frontend/formula own_albedo bolt_frontend_formula bolt_frontend_triangles bolt_backend_assembly bolt_scene)
bolt_check(frontend/formula wide_line bolt_frontend_formula bolt_frontend_triangles bolt_backend_gaze bolt_scene)
bolt_check(frontend/formula patches_face bolt_frontend_formula bolt_frontend_triangles bolt_backend_gaze bolt_scene)
bolt_check(frontend/formula open_directions bolt_frontend_formula bolt_frontend_triangles bolt_backend_assembly bolt_scene)
bolt_check(frontend/formula lamp_sides bolt_frontend_formula bolt_frontend_triangles bolt_backend_assembly bolt_scene)

# The check of the scale (checks/frontend/formula/): a scene with its lengths multiplied by a power of two gives the same tables, in single precision.
bolt_check_single(frontend/formula scaled_tables bolt_frontend_formula bolt_frontend_triangles bolt_backend_assembly bolt_scene)

# The check of the balance's sweeps on factors (checks/frontend/formula/): where a factor leaves the finite range of single precision the logarithms go on.
bolt_check_single(frontend/formula factor_sweeps bolt_frontend_formula bolt_frontend_triangles bolt_backend_assembly bolt_scene)
