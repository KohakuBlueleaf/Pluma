# frontend/triangles: the cell contract and the kind of cell made of triangles.
bolt_module(frontend/triangles bolt_geometry bolt_scene bolt_material
            bolt_backend_interface bolt_backend_carry bolt_unified bolt_frontend_handmade
            bolt_frontend_empty bolt_frontend_formula bolt_frontend_common)
bolt_folders(frontend/triangles pieces region surface)

bolt_property(frontend/triangles/properties ownership bolt_frontend_triangles)
bolt_property(frontend/triangles/properties solid_angle bolt_frontend_triangles)

bolt_app(frontend/triangles render_scene bolt_frontend_triangles bolt_backend_read
         bolt_backend_solve bolt_backend_lamp bolt_backend_carry bolt_backend_assembly
         bolt_io)


bolt_app(frontend/triangles legal_scene bolt_frontend_triangles bolt_backend_assembly
         bolt_unified)

bolt_app(frontend/triangles furnace_faces bolt_frontend_triangles bolt_backend_lamp
         bolt_backend_carry bolt_backend_assembly)

bolt_check(frontend/triangles glass_in_medium bolt_frontend_triangles bolt_scene)
bolt_check(frontend/triangles lamp_pieces bolt_frontend_triangles bolt_scene)
bolt_check(frontend/triangles event_at bolt_frontend_triangles bolt_scene)
bolt_check_single(frontend/triangles surface_cuts bolt_frontend_triangles bolt_scene)
bolt_check(frontend/triangles shared_edges bolt_frontend_triangles bolt_frontend_formula bolt_scene)
bolt_check_single(frontend/triangles shared_edges_single bolt_frontend_triangles bolt_frontend_formula bolt_scene)

bolt_check(frontend/triangles source_forms bolt_frontend_triangles bolt_frontend_emitter bolt_frontend_handmade
           bolt_backend_assembly bolt_scene)
