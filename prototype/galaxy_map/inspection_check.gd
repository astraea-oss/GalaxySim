extends SceneTree

const GalaxyMap = preload("res://galaxy_map.tscn")

var failures: PackedStringArray = []


func _initialize() -> void:
	call_deferred("_run")


func _check(condition: bool, description: String) -> void:
	if not condition:
		failures.append(description)


func _wait_for_catalogue(map: Control, expected_x: float) -> bool:
	for attempt in range(150):
		var catalogue: Dictionary = map.catalog.catalogue
		if not catalogue.is_empty() and is_equal_approx(float(catalogue["centre_pc"][0]), expected_x):
			return true
		await create_timer(0.10).timeout
	return false


func _click(chart: Control, object: Dictionary, double_click: bool = false) -> void:
	var pc: Array = object["pc"]
	var local: Vector2 = chart.to_screen(Vector2(float(pc[0]), float(pc[1])), float(pc[2]))
	for pressed in [true, false]:
		var event := InputEventMouseButton.new()
		event.position = chart.get_global_transform() * local
		event.button_index = MOUSE_BUTTON_LEFT
		event.pressed = pressed
		event.double_click = double_click and pressed
		event.button_mask = MOUSE_BUTTON_MASK_LEFT if pressed else 0
		root.push_input(event, true)


func _run() -> void:
	root.size = Vector2i(1280, 800)
	var map := GalaxyMap.instantiate()
	root.add_child(map)
	if not await _wait_for_catalogue(map, 8178):
		printerr("The live Sol catalogue did not load: ", map.catalog.object_status.text)
		quit(1)
		return

	var catalogue: Dictionary = map.catalog.catalogue
	var chart: Control = map.chart
	_check(chart.zoom >= 120, "the map opens within reach of individual stars")
	_check(catalogue["radius_pc"] == 10 and catalogue["centre_pc"][2] == 20, "uses the model's Sol volume")
	_check(int(catalogue["counts"]["M"]) > 200, "the statistics cover the generated M dwarfs")
	_check(float(catalogue["luminosity_lsun"]) > 0 and "Total stellar light" in map.catalog.sector_status.text,
			"the local catalogue reports aggregate light")
	map.catalog.object_filter.select(map.catalog.LAYERS.find("Bright stars"))
	map.catalog.object_filter.item_selected.emit(map.catalog.object_filter.selected)
	_check(chart._visible_stars == catalogue["bright_stars"] and map.catalog.object_list.item_count == 8,
			"the local bright-star list and plot use the sphere's brightest stars")
	map.catalog.star_filter.select(map.catalog.KIND_ORDER.find("M") + 1)
	map.catalog.star_filter.item_selected.emit(map.catalog.star_filter.selected)
	_check(chart.layer_filter == "Stars" and chart.star_filter == "M", "the type dropdown applies the map filter")
	_check(map.catalog.object_list.item_count == min(int(catalogue["marker_limit_per_type"]), int(catalogue["counts"]["M"])),
			"the list and plotted catalogue show the filtered M dwarfs")
	var star: Dictionary = chart._visible_stars[0]
	_click(chart, star)
	_check(chart.selected_object.get("id") == star["id"], "clicking a plotted star selects that generated object")
	_check("Iron abundance" in map.catalog.selection.text, "stellar details include chemistry and age")
	chart.set_destination()
	_check(chart.destination_kind == "M" and chart.destination_height != null, "an individual star is a route target")
	var pos: Array = star["pc"]
	var true_distance := Vector3(8178, 0, 20).distance_to(Vector3(pos[0], pos[1], pos[2]))
	_check(absf(chart.distance_to_destination() - true_distance) < 0.001, "stellar routes use actual 3D distances")
	chart.zoom_at(chart.size * 0.5, 1.24)
	var zoom_before: float = chart.zoom
	var catalogue_before: Dictionary = chart.region
	_click(chart, star, true)
	_check(chart.camera_pc.distance_to(Vector2(pos[0], pos[1])) < 0.001
			and is_equal_approx(chart.camera_height_pc, pos[2]), "double-click centres the view on the star in 3D")
	_check(is_equal_approx(chart.zoom, zoom_before), "double-click preserves the current zoom")
	_check(chart.region == catalogue_before and map.region_loader._wanted.is_empty(),
			"double-click on a star keeps the current catalogue and requests no new region")

	map._fit_galaxy()
	var group: Dictionary = chart.group_catalogue[0]
	var centre: Array = group["pc"]
	chart.focus_at(Vector2(centre[0], centre[1]), 10.0)
	_click(chart, group)
	_check(chart.selected_object.get("id") == group["id"], "clicking an overview group selects a generated group")
	_check("at birth" in map.catalog.selection.text, "group details include the target birth mass")
	var solar_sector: Dictionary = chart.light_sectors.sector_at(Vector3(8178, 0, 20))
	_check(solar_sector.get("lower_pc") == Vector3(8000, 0, 0) and solar_sector.get("edge_pc") == 2000,
			"the overview supplies 3D sector bounds")
	chart.select_point(Vector2(8178, 0), 20.0)
	map.catalog.object_filter.select(map.catalog.LAYERS.find("Bright stars"))
	map.catalog.object_filter.item_selected.emit(map.catalog.object_filter.selected)
	_check(map.catalog.object_list.item_count == solar_sector.get("bright_stars", []).size()
			and "Estimated stellar light" in map.catalog.sector_status.text, "bright-star list and light come from the selected cube")
	var bright_stars: Array = solar_sector.get("bright_stars", [])
	if not bright_stars.is_empty():
		var bright: Dictionary = bright_stars[0]
		var pc: Array = bright["pc"]
		chart.focus_at(Vector2(pc[0], pc[1]), 20.0, pc[2])
		_click(chart, bright)
		_check(chart.selected_object.get("id") == bright["id"] and "L☉" in map.catalog.selection.text,
				"clicking a bright marker selects an indexed generated star and shows its luminosity")
	_check(not chart.nebula_catalogue.is_empty(), "the overview contains generated nebulae")
	if not chart.nebula_catalogue.is_empty():
		var nebula: Dictionary = chart.nebula_catalogue[0]
		var pc: Array = nebula["pc"]
		chart.focus_at(Vector2(pc[0], pc[1]), 30.0, pc[2])
		map.catalog.object_filter.select(map.catalog.LAYERS.find("Nebulae"))
		map.catalog.object_filter.item_selected.emit(map.catalog.object_filter.selected)
		_click(chart, nebula)
		_check(chart.selected_object.get("id") == nebula["id"] and "ionizing stars" in map.catalog.selection.text,
				"clicking the nebula shows its ionizing stars and group")
		map._inspect_focus(2)
		_check(await _wait_for_catalogue(map, pc[0]), "the nebula's local catalogue loads")
		var local_nebulae: Array = map.catalog.catalogue.get("nebulae", [])
		_check(nebula in local_nebulae and map.catalog.object_list.item_count == local_nebulae.size(),
				"the nebula is reproduced with the same ID and radius at local scale")

	map.tabs.current_tab = 1
	map.coord_x.text = "-12.09"
	map.coord_y.text = "2.65"
	map.coord_y.text_submitted.emit(map.coord_y.text)
	_check(await _wait_for_catalogue(map, -12090), "the map generates an inspectable far-side region on demand")
	_check(chart.region["centre_pc"][0] == -12090, "the map shows the new region's actual coordinates")
	map.tabs.current_tab = 2
	_check(chart.layer_filter == "Saved builds", "the construction tab enables the build layer")
	if map.constructions.sol_build_count > 0:
		_check("blocks" in map.constructions.details.text, "saved builds show their actual placed block counts")
		_check(chart.saved_build_count == map.constructions.sol_build_count, "Sol's marker reflects the saved builds")

	for failure in failures:
		printerr(failure)
	print("Galaxy inspection checks: %s" % ("passed" if failures.is_empty() else "failed"))
	quit(0 if failures.is_empty() else 1)
