# material: the medium's law and the materials.
bolt_module(material)

bolt_check(material medium_law bolt_material)
bolt_check(material rough_law bolt_material)
bolt_check(material glass_law bolt_material)
bolt_check(material frosted_law bolt_material)
bolt_check(material opacity_law bolt_material)
bolt_check(material clearcoat_law bolt_material)
bolt_check(material shading_law bolt_material)
bolt_check(material normal_map_law bolt_material)
bolt_check(material rough_values bolt_material)

# A root of a number below 0 sets no error number and no flag there: the loop over directions goes eight at a time.
set_source_files_properties(${CMAKE_CURRENT_LIST_DIR}/rough_values.cpp PROPERTIES COMPILE_OPTIONS "-fno-math-errno;-fno-trapping-math")
