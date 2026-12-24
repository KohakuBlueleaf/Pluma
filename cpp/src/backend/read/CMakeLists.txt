# backend/read: the read, from the solved field to the picture.
bolt_module(backend/read bolt_backend_carry bolt_backend_assembly bolt_backend_solve
            bolt_backend_pencil bolt_backend_frame bolt_backend_channels bolt_unified)

foreach(T ${BOLT_TYPES})
    target_sources(bolt_backend_read_${T} PRIVATE
                   ${BOLT_ROOT}/src/backend/read/front/ask.cpp
                   ${BOLT_ROOT}/src/backend/read/front/blockers.cpp
                   ${BOLT_ROOT}/src/backend/read/front/complement.cpp
                   ${BOLT_ROOT}/src/backend/read/front/control.cpp
                   ${BOLT_ROOT}/src/backend/read/front/even_lamp.cpp
                   ${BOLT_ROOT}/src/backend/read/front/flight_light.cpp
                   ${BOLT_ROOT}/src/backend/read/front/flight_lines.cpp
                   ${BOLT_ROOT}/src/backend/read/front/known_lamps.cpp
                   ${BOLT_ROOT}/src/backend/read/front/known_sky.cpp
                   ${BOLT_ROOT}/src/backend/read/front/lamps.cpp
                   ${BOLT_ROOT}/src/backend/read/front/light.cpp
                   ${BOLT_ROOT}/src/backend/read/front/record.cpp
                   ${BOLT_ROOT}/src/backend/read/front/scattered.cpp
                   ${BOLT_ROOT}/src/backend/read/front/shaft.cpp
                   ${BOLT_ROOT}/src/backend/read/front/sky_seen.cpp
                   ${BOLT_ROOT}/src/backend/read/front/walk.cpp
                   ${BOLT_ROOT}/src/backend/read/spatial/calibration.cpp
                   ${BOLT_ROOT}/src/backend/read/spatial/charts.cpp
                   ${BOLT_ROOT}/src/backend/read/spatial/fit.cpp
                   ${BOLT_ROOT}/src/backend/read/spatial/transport.cpp)
endforeach()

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

bolt_check(backend/read lamps_both_sides bolt_backend_read bolt_backend_carry bolt_backend_pencil bolt_frontend_triangles
           bolt_scene)

bolt_check(backend/read known_lamps bolt_backend_read bolt_backend_carry bolt_backend_pencil bolt_frontend_triangles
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
