# frontend/group: many cells in one box that answer as one.
bolt_module(frontend/group bolt_frontend_common bolt_backend_carry bolt_scene)
bolt_check(frontend/group group_answers bolt_frontend_group bolt_frontend_handmade)
bolt_check(frontend/group alike_groups bolt_frontend_group bolt_frontend_handmade)
