extends SceneTree
## Headless check of the planet survey, the system view and the transitions to and from the map.

const GalaxyMap = preload("res://galaxy_map.tscn")
const SystemView = preload("res://system_view.gd")

var failures: PackedStringArray = []


func _initialize() -> void:
	call_deferred("_run")


func _check(condition: bool, description: String) -> void:
	if not condition:
		failures.append(description)


func _wait(condition: Callable, seconds: float = 60.0) -> bool:
	var steps := int(seconds / 0.1)
	for attempt in steps:
		if condition.call():
			return true
		await create_timer(0.1).timeout
	return condition.call()


func _click_at(global: Vector2) -> void:
	for pressed in [true, false]:
		var event := InputEventMouseButton.new()
		event.position = global
		event.global_position = global
		event.button_index = MOUSE_BUTTON_LEFT
		event.pressed = pressed
		event.button_mask = MOUSE_BUTTON_MASK_LEFT if pressed else 0
		root.push_input(event, true)


func _press(button: Control) -> void:
	_click_at(button.get_global_rect().get_center())


func _click_marker(chart: Control, object: Dictionary) -> void:
	var pc: Array = object["pc"]
	_click_at(chart.get_global_transform() * chart.to_screen(Vector2(float(pc[0]), float(pc[1])), float(pc[2])))


func _choose_layer(map: Control, layer: String) -> void:
	map.catalog.object_filter.select(map.catalog.LAYERS.find(layer))
	map.catalog.object_filter.item_selected.emit(map.catalog.object_filter.selected)


func _open_and_wait(map: Control, object: Dictionary) -> bool:
	map.open_system(object)
	var expected: String = object.get("system_id", map.catalog.system_id_of(object))
	return await _wait(func() -> bool: return map.system_view.record.get("id", "") == expected)


func _frame_matches(view: SystemView) -> bool:
	var counts := {"star": 0, "planet": 0, "belt": 0}
	for body: Dictionary in view.bodies_in_frame():
		counts[body["kind"]] += 1
	var host := view.current_host()
	return counts["star"] == view.record["stars"].size() and counts["planet"] == int(host["planets"]) \
			and counts["belt"] == int(host["belts"])


func _run() -> void:
	root.size = Vector2i(1280, 800)
	var map := GalaxyMap.instantiate()
	root.add_child(map)
	var catalog: Control = map.catalog
	var chart: Control = map.chart
	var view: SystemView = map.system_view
	if not await _wait(func() -> bool: return not catalog.catalogue.is_empty()):
		printerr("The Sol catalogue did not load: ", catalog.object_status.text)
		quit(1)
		return
	_check(await _wait(func() -> bool: return not catalog.survey.is_empty(), 90.0), "the region planet survey loads")
	var survey: Dictionary = catalog.survey
	_check("systems have planets" in catalog.planet_status.text and "rogue planets" in catalog.planet_status.text,
			"the catalogue reports planet and rogue totals")

	# Kepler positions: periapse and apoapse land on the drawn ellipse.
	var peri := SystemView.kepler_position(2.0, 0.9, 100.0, 0.0, 0.0, 0.0)
	var apo := SystemView.kepler_position(2.0, 0.9, 100.0, 0.0, 180.0, 0.0)
	_check(absf(peri.length() - 0.2) < 1e-6 and absf(apo.length() - 3.8) < 1e-6,
			"an e = 0.9 orbit puts the planet at a(1 − e) and a(1 + e)")

	_choose_layer(map, "Planetary systems")
	var systems: Array = survey["planetary_systems"]
	_check(catalog.object_list.item_count == systems.size() and chart._visible_stars.size() == systems.size(),
			"the planetary-systems layer lists and plots the surveyed systems")
	var all_have_planets := true
	for object: Dictionary in systems:
		all_have_planets = all_have_planets and int(object["planets"]) > 0
	_check(all_have_planets, "the planetary-systems layer holds only systems with planets")

	var richest: Dictionary = systems[0]
	for object: Dictionary in systems:
		if int(object["planets"]) > int(richest["planets"]):
			richest = object
	_click_marker(chart, richest)
	_check(chart.selected_object.get("id") == richest["id"], "clicking a planetary system selects its star")
	_check(catalog.open_button.visible and str(richest["summary"]) in catalog.selection.text,
			"the star's details show its system summary and an Open system button")
	var zoom_before: float = chart.zoom
	var region_before: Dictionary = chart.region
	_press(catalog.open_button)
	_check(await _wait(func() -> bool: return view.record.get("id", "") == richest["system_id"]),
			"Open system loads the selected system")
	_check(view.visible and not chart.visible and map.tabs.get_current_tab_control() == map.system_panel,
			"the system view replaces the chart and shows the System tab")
	_check(not chart.is_processing_input(), "the hidden chart takes no input")
	_check(_frame_matches(view), "one body is drawn per star, planet and belt of the chosen centre")
	_check(view.record["summary"] == richest["summary"], "the record and the survey agree on the summary")

	view.speed_picker.select(0)
	view.speed_picker.item_selected.emit(0)
	await process_frame
	var planet: Dictionary = {}
	for body: Dictionary in view.bodies_in_frame():
		if body["kind"] == "planet" and planet.is_empty():
			planet = body
	if not planet.is_empty():
		_click_at(view.get_global_transform() * view.to_screen(planet["au"]))
		await process_frame
		_check(view.selected_key == planet["key"] and str(planet["data"]["designation"]) in map.system_panel.details.text,
				"clicking a planet shows its card")

	_press(view.back_button)
	await process_frame
	_check(chart.visible and not view.visible and chart.is_processing_input(), "Back returns to the live chart")
	_check(is_equal_approx(chart.zoom, zoom_before) and chart.region == region_before
			and chart.selected_object.get("id") == richest["id"], "Back keeps the zoom, region and selection")

	# A companion opened from the list, then host switching.
	_choose_layer(map, "Stars")
	var companion: Dictionary = {}
	for index in catalog._listed.size():
		var object: Dictionary = catalog._listed[index]
		if str(object["id"]).split(":").size() == 6:
			companion = object
			catalog.object_list.select(index)
			catalog.object_list.item_selected.emit(index)
			break
	_check(not companion.is_empty(), "the Sol region contains a companion star")
	if not companion.is_empty():
		_press(catalog.open_button)
		var expected: String = catalog.system_id_of(companion)
		_check(await _wait(func() -> bool: return view.record.get("id", "") == expected),
				"a companion opens its whole system")
		var hosts: Array = view.record["hosts"]
		_check(hosts.size() >= 3 and view.record["stars"].size() >= 2, "a multiple system lists every orbit centre")
		var other := (view.host_index + 1) % hosts.size()
		view.host_picker.select(other)
		view.host_picker.item_selected.emit(other)
		_check(view.host_index == other and _frame_matches(view), "the host selector switches the orbit centre")
		_press(view.back_button)
		await process_frame

	# Opening a second system while the first is still loading shows the second.
	var first: Dictionary = systems[systems.size() - 1]
	var second: Dictionary = systems[systems.size() - 2]
	map.open_system(first)
	_check(await _open_and_wait(map, second), "opening a second system while the first loads shows the second")
	map._leave_system()

	_choose_layer(map, "Rogue planets")
	var rogues: Array = survey["rogues"]
	_check(catalog.object_list.item_count == mini(int(survey["marker_limit"]), int(survey["rogue_count"])),
			"the rogue layer lists the nearest rogue planets")
	if not rogues.is_empty():
		_click_marker(chart, rogues[0])
		_check(chart.selected_object.get("id") == rogues[0]["id"] and "internal heat" in catalog.selection.text
				and not catalog.open_button.visible, "clicking a rogue planet shows its details")

	_choose_layer(map, "Notable systems")
	var notable: Array = survey["notable_systems"]
	var ordered := true
	for index in notable.size():
		ordered = ordered and float(notable[index]["interest"]) >= 2.0 \
				and (index == 0 or float(notable[index]["interest"]) <= float(notable[index - 1]["interest"]))
	_check(catalog.object_list.item_count == notable.size() and ordered,
			"the notable layer lists notable systems, most unusual first")
	if not notable.is_empty():
		_check(await _open_and_wait(map, notable[0]), "a notable system opens")
		var result: Dictionary = view.record["interest"]
		_check(is_equal_approx(float(result["interest"]), float(notable[0]["interest"]))
				and str(result["tier"]).capitalize() in map.system_panel.interest.text
				and str(result["reasons"][0]["label"]) in map.system_panel.interest.text,
				"the System tab shows the same interest and its reasons")
		map._leave_system()

	# Flight pack export (what SM2 flies): the open system and its neighbours within 35 ly.
	_check(await _open_and_wait(map, systems[0]), "a system opens before exporting its flight pack")
	var record: Dictionary = view.record
	var pc: Array = record["pc"]
	var path := ProjectSettings.globalize_path("user://flight_pack.json")
	var reply: Variant = JSON.parse_string(ClassDB.class_call_static("GalaxyTools", "run", PackedStringArray([
			"pack", "--seed", map.seed, "--system-id", record["id"], "--pc", String.num(float(pc[0]), 6),
			String.num(float(pc[1]), 6), String.num(float(pc[2]), 6), "--output", path])))
	_check(reply is Dictionary and not reply.has("error"), "the flight pack exports: %s" % reply)
	var pack: Variant = JSON.parse_string(FileAccess.get_file_as_string("user://flight_pack.json"))
	_check(pack is Dictionary and pack["start"] == systems[0]["system_id"] and pack["systems"].size() > 1,
			"the flight pack starts at the opened system and includes its neighbours")
	map._leave_system()

	map._fit_galaxy()
	var bright: Dictionary = chart.bright_catalogue[0]
	_check(await _open_and_wait(map, bright), "an overview bright star opens its system")
	map._leave_system()

	for failure in failures:
		printerr(failure)
	print("System view checks: %s" % ("passed" if failures.is_empty() else "failed"))
	quit(0 if failures.is_empty() else 1)
