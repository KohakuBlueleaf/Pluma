# backend/gaze: the solve that starts from the measurement (docs/gaze.md).
bolt_module(backend/gaze bolt_backend_carry bolt_backend_assembly bolt_backend_empty bolt_backend_interface
            bolt_backend_solve bolt_unified)
bolt_folders(backend/gaze demand demand/waves drive hand_over look sources sources/lamps sources/lines sources/points world world/asset world/space)

bolt_check(backend/gaze lamps_with_maps bolt_backend_gaze bolt_backend_lamp bolt_backend_read bolt_backend_pencil
           bolt_backend_carry bolt_backend_assembly bolt_frontend_triangles bolt_scene)
bolt_check(backend/gaze product_rows bolt_backend_assembly bolt_frontend_triangles bolt_frontend_handmade bolt_scene)
bolt_app(backend/gaze gaze_world bolt_backend_gaze bolt_frontend_triangles bolt_frontend_handmade bolt_scene)
bolt_app(backend/gaze gaze_turned bolt_backend_gaze bolt_backend_lamp bolt_frontend_triangles bolt_frontend_handmade
         bolt_scene)
bolt_app(backend/gaze gaze_look bolt_backend_gaze bolt_frontend_triangles bolt_frontend_handmade bolt_scene)
bolt_app(backend/gaze gaze_raster bolt_backend_gaze bolt_frontend_triangles bolt_frontend_handmade bolt_scene)
bolt_app(backend/gaze gaze_through bolt_backend_gaze bolt_frontend_triangles bolt_frontend_handmade bolt_scene)
bolt_app(backend/gaze render_gaze bolt_backend_fused bolt_backend_gaze bolt_backend_read bolt_backend_pencil bolt_backend_frame
         bolt_backend_solve bolt_backend_lamp bolt_backend_carry bolt_backend_assembly bolt_frontend_triangles
         bolt_frontend_group bolt_frontend_handmade bolt_scene bolt_io)
bolt_check(backend/gaze demand_hand bolt_backend_gaze)
bolt_app(backend/gaze gaze_region bolt_backend_gaze bolt_frontend_triangles bolt_frontend_handmade bolt_scene)
bolt_check(backend/gaze gaze_drive bolt_backend_gaze)
bolt_check(backend/gaze seen_polygon bolt_backend_gaze)
bolt_check(backend/gaze history bolt_backend_gaze bolt_frontend_handmade bolt_frontend_empty bolt_frontend_triangles
           bolt_scene)
bolt_check(backend/gaze flight_record bolt_backend_gaze bolt_frontend_triangles bolt_scene)
bolt_check(backend/gaze gaze_unfound bolt_backend_gaze bolt_frontend_triangles bolt_scene)
bolt_check_single(backend/gaze turned_solve bolt_backend_gaze bolt_backend_lamp bolt_backend_carry
                  bolt_backend_assembly bolt_frontend_triangles bolt_scene)
bolt_check(backend/gaze own_lines bolt_backend_gaze bolt_frontend_triangles bolt_scene)
bolt_check(backend/gaze line_tiles bolt_backend_gaze)
bolt_check(backend/gaze connections bolt_backend_gaze bolt_frontend_handmade)
bolt_check(backend/gaze lamp_cover bolt_backend_gaze bolt_backend_assembly bolt_frontend_group bolt_frontend_handmade
           bolt_frontend_empty)
bolt_check(backend/gaze past_the_field bolt_backend_gaze bolt_frontend_handmade)
bolt_check(backend/gaze gaze_sources bolt_backend_gaze bolt_frontend_handmade bolt_frontend_empty)
bolt_check(backend/gaze laid_anew bolt_backend_gaze bolt_frontend_handmade bolt_frontend_empty)
bolt_check(backend/gaze asset_description bolt_backend_gaze bolt_frontend_triangles bolt_scene)
bolt_check(backend/gaze clear_glass bolt_backend_gaze bolt_frontend_triangles bolt_scene)
bolt_check(backend/gaze shut_in bolt_backend_gaze bolt_frontend_handmade)
bolt_check(backend/gaze lamp_nodes bolt_backend_gaze bolt_backend_assembly bolt_frontend_group bolt_frontend_handmade bolt_frontend_empty
           bolt_frontend_triangles bolt_scene)
bolt_check(backend/gaze coarse_faces bolt_backend_gaze bolt_backend_assembly bolt_frontend_group bolt_frontend_handmade bolt_frontend_empty
           bolt_frontend_triangles bolt_scene)

# The property programs (apps/backend/gaze/properties/), on the full solve and on the gaze.
foreach(program gaze_truths gaze_furnace gaze_grown gaze_fresh gaze_repeat gaze_late)
    bolt_property(backend/gaze/properties ${program} bolt_backend_gaze bolt_backend_frame bolt_backend_solve
                  bolt_backend_lamp bolt_backend_carry bolt_backend_assembly bolt_frontend_handmade bolt_frontend_empty
                  bolt_frontend_triangles bolt_scene)
endforeach()
