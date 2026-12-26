# backend/read: the read, from the solved field to the picture.
bolt_module(backend/read bolt_backend_carry bolt_backend_assembly bolt_backend_solve
            bolt_backend_pencil bolt_backend_frame bolt_backend_channels bolt_unified)

bolt_folders(backend/read camera front front/lamps front/places lights run sky spatial)

bolt_app(backend/read render_unified bolt_backend_read bolt_backend_frame bolt_backend_solve bolt_backend_lamp
         bolt_backend_carry bolt_backend_assembly bolt_frontend_handmade bolt_io)

bolt_app(backend/read read_scene bolt_backend_read bolt_backend_pencil bolt_backend_frame bolt_backend_solve
         bolt_backend_lamp bolt_backend_carry bolt_backend_assembly bolt_frontend_triangles bolt_frontend_handmade
         bolt_scene bolt_io)

bolt_app(backend/read read_halves bolt_backend_read bolt_backend_pencil bolt_backend_frame bolt_backend_solve
         bolt_backend_lamp bolt_backend_carry bolt_backend_assembly bolt_frontend_triangles bolt_frontend_handmade
         bolt_scene bolt_io)

bolt_app(backend/read read_bench bolt_backend_read bolt_backend_pencil bolt_backend_frame bolt_backend_solve
         bolt_backend_lamp bolt_backend_carry bolt_backend_assembly bolt_frontend_triangles bolt_frontend_handmade
         bolt_scene bolt_io)

bolt_app(backend/read read_combine bolt_io)

bolt_app(backend/read read_stats bolt_io)

bolt_app(backend/read read_table bolt_io)

bolt_check(backend/read spatial_fit bolt_backend_read)

bolt_check(backend/read scattered bolt_backend_read bolt_backend_gaze bolt_backend_carry bolt_backend_assembly
           bolt_frontend_formula bolt_frontend_triangles bolt_scene)

bolt_check(backend/read lobe_lines bolt_backend_read bolt_backend_gaze bolt_backend_carry bolt_backend_assembly
           bolt_frontend_formula bolt_frontend_triangles bolt_scene)

bolt_check(backend/read lamps_both_sides bolt_backend_read bolt_backend_carry bolt_backend_pencil bolt_frontend_triangles
           bolt_scene)

bolt_check(backend/read known_lamps bolt_backend_read bolt_backend_carry bolt_backend_pencil bolt_backend_lamp bolt_frontend_triangles
           bolt_scene)

bolt_check(backend/read mirrored_lamps bolt_backend_read bolt_backend_carry bolt_backend_pencil bolt_frontend_triangles
           bolt_scene)

bolt_check(backend/read known_sky bolt_backend_read bolt_backend_carry bolt_backend_pencil bolt_frontend_triangles
           bolt_scene)

bolt_check(backend/read sky_parts bolt_backend_read bolt_backend_carry bolt_backend_assembly bolt_frontend_triangles
           bolt_scene)

bolt_check(backend/read medium_repetitions bolt_backend_read bolt_backend_frame bolt_backend_lamp bolt_backend_solve
           bolt_backend_pencil bolt_backend_carry bolt_backend_assembly bolt_frontend_triangles bolt_scene)

bolt_check(backend/read medium_light bolt_backend_read bolt_backend_frame bolt_backend_lamp bolt_backend_solve
           bolt_backend_pencil bolt_backend_carry bolt_backend_assembly bolt_frontend_triangles bolt_scene)

# The light of a sun by a mirror, a pane and a bent mirror, on metal and matt, and a scene without such light.
bolt_check(backend/read unfound_light bolt_backend_read bolt_backend_frame bolt_backend_lamp bolt_backend_solve
           bolt_backend_pencil bolt_backend_carry bolt_backend_assembly bolt_frontend_triangles bolt_scene)

bolt_check(backend/read flight_halves bolt_backend_read bolt_backend_frame bolt_backend_lamp bolt_backend_solve
           bolt_backend_pencil bolt_backend_carry bolt_backend_assembly bolt_frontend_triangles bolt_scene)

bolt_check(backend/read place_sums bolt_backend_read)
bolt_check(backend/read places bolt_backend_read bolt_backend_gaze bolt_backend_frame bolt_backend_lamp
           bolt_backend_solve bolt_backend_pencil bolt_backend_carry bolt_backend_assembly bolt_frontend_triangles bolt_scene)

bolt_check(backend/read surface_in_medium bolt_backend_read bolt_backend_frame bolt_backend_lamp bolt_backend_solve
           bolt_backend_pencil bolt_backend_carry bolt_backend_assembly bolt_frontend_triangles bolt_scene)

# The property programs (apps/backend/read/properties/).
# (In either type: its claims are judged by the rounding of the type.)
bolt_app(backend/read/properties known_lamps bolt_backend_read bolt_backend_pencil bolt_backend_carry
         bolt_frontend_triangles bolt_scene)

bolt_property(backend/read/properties closed_room bolt_backend_read bolt_backend_solve bolt_backend_lamp bolt_backend_carry
               bolt_backend_assembly bolt_frontend_handmade bolt_io)

bolt_property(backend/read/properties unknown_cells bolt_backend_read bolt_backend_pencil bolt_backend_frame
               bolt_backend_solve bolt_backend_lamp bolt_backend_carry bolt_backend_assembly bolt_frontend_triangles
               bolt_frontend_handmade bolt_scene bolt_io)
bolt_check(backend/read pixel_area bolt_backend_read bolt_frontend_group bolt_frontend_handmade)

# The roots in the loops over patches and over near events set no error number and no flag: they go eight at a time.
set_source_files_properties(${CMAKE_CURRENT_LIST_DIR}/front/places/lit_patches.cpp
                            ${CMAKE_CURRENT_LIST_DIR}/front/places/event_ways.cpp PROPERTIES COMPILE_OPTIONS "-fno-math-errno;-fno-trapping-math")
