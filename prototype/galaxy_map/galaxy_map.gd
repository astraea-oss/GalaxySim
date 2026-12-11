extends Control

const StarChart = preload("res://star_chart.gd")
const CatalogPanel = preload("res://catalog_panel.gd")
const RegionLoader = preload("res://region_loader.gd")
const ConstructionPanel = preload("res://construction_panel.gd")
const SystemLoader = preload("res://system_loader.gd")
const SystemView = preload("res://system_view.gd")
const SystemPanel = preload("res://system_panel.gd")
const MAP_DATA := "res://galaxy_navigation.json"
const INK := Color("#e5f0f4")
const MUTED := Color("#9cb8c5")
const ACCENT := Color("#7fe4bf")
const PANEL := Color("#11212d")
const BORDER := Color("#2e495a")

var chart: StarChart
var destination_button: Button
var start_button: Button
var clear_button: Button
var coord_x: LineEdit
var coord_y: LineEdit
var coord_z: LineEdit
var coord_error: Label
var origin_label: Label
var focus_label: Label
var selection_label: Label
var route_label: Label
var metadata: Label
var measurement_picker: OptionButton
var guide_key: Label
var tabs: TabContainer
var catalog: CatalogPanel
var constructions: ConstructionPanel
var region_loader: RegionLoader
var survey_loader: SystemLoader
var record_loader: SystemLoader
var flight_loader: SystemLoader
var launch_flights := true  # headless checks export the pack without opening a window
var flight_status := ""
var _flight_key := ""
var _flight_ship := "reference"
var system_view: SystemView
var system_panel: SystemPanel
var system_open := false
var _survey_key := ""
var _record_key := ""
var _opening_component := 0
var _held_region: Dictionary = {}
var _held_survey: Dictionary = {}
var seed := "42"
var model_version := 0
var solar_pc := Vector2.ZERO
var solar_height := 20.0
var halo_sample_fraction := 0.0


func _ready() -> void:
	_build_interface()
	var data: Variant = JSON.parse_string(FileAccess.get_file_as_string(MAP_DATA))
	if not data is Dictionary or not data.has("groups") or data.get("cloud_dimensions", 0) != 3:
		metadata.text = "Map data missing"
		coord_error.text = "Generate the map from the galaxy simulator before opening this scene."
		return
	chart.set_galaxy(data)
	seed = str(data["seed"])
	model_version = int(data["model_version"])
	solar_pc = chart.origin_pc
	solar_height = float(data.get("sun_height_pc", 20))
	chart.saved_build_count = constructions.sol_build_count
	var population_counts: Dictionary = data.get("cloud_population_counts", {})
	if not data["cloud_pc"].is_empty():
		halo_sample_fraction = float(population_counts.get("Stellar halo", 0)) / data["cloud_pc"].size()
	metadata.text = "Model %d  ·  Seed %s" % [model_version, seed]
	_set_overview_catalogue(solar_pc)
	_refresh_navigation()
	_refresh_focus()
	if get_meta("start_at_sol", true) and "--overview" not in OS.get_cmdline_user_args():
		_inspect_sol()


func _build_interface() -> void:
	theme = Theme.new()
	theme.default_font_size = 15
	var shell := MarginContainer.new()
	shell.set_anchors_and_offsets_preset(Control.PRESET_FULL_RECT)
	for side in ["left", "top", "right", "bottom"]:
		shell.add_theme_constant_override("margin_" + side, 20)
	add_child(shell)
	var layout := VBoxContainer.new()
	layout.add_theme_constant_override("separation", 12)
	shell.add_child(layout)

	var header := HBoxContainer.new()
	header.add_theme_constant_override("separation", 9)
	layout.add_child(header)
	var heading := _label("Galaxy map", 26, INK)
	heading.autowrap_mode = TextServer.AUTOWRAP_OFF
	heading.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	header.add_child(heading)
	header.add_child(_button("Fit galaxy", _fit_galaxy))
	header.add_child(_button("Inspect Sol", _inspect_sol))
	var camera_view := OptionButton.new()
	for camera_label in ["3D orbit", "Face-on", "Edge-on"]:
		camera_view.add_item(camera_label)
	camera_view.item_selected.connect(func(index: int) -> void:
		_leave_system()
		chart.set_view_angles(StarChart.DEFAULT_YAW if index == 0 else 0.0, [StarChart.DEFAULT_TILT, 0.0, 90.0][index])
	)
	header.add_child(camera_view)
	measurement_picker = OptionButton.new()
	measurement_picker.add_item("From grid centre")
	measurement_picker.add_item("From journey start")
	measurement_picker.item_selected.connect(func(index: int) -> void:
		chart.set_measure_from_start(index == 1)
	)
	header.add_child(measurement_picker)
	var guides := CheckButton.new()
	guides.text = "Arm guides"
	guides.button_pressed = true
	guides.toggled.connect(_set_guides)
	header.add_child(guides)

	var split := HBoxContainer.new()
	split.add_theme_constant_override("separation", 12)
	split.size_flags_vertical = Control.SIZE_EXPAND_FILL
	layout.add_child(split)
	chart = StarChart.new()
	chart.name = "StarChart"
	chart.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	chart.navigation_changed.connect(_refresh_navigation)
	chart.focus_changed.connect(_refresh_focus)
	chart.camera_orbited.connect(func() -> void: camera_view.select(0))
	split.add_child(chart)
	system_view = SystemView.new()
	system_view.name = "SystemView"
	system_view.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	system_view.visible = false
	system_view.set_process(false)
	split.add_child(system_view)

	var sidebar := PanelContainer.new()
	sidebar.custom_minimum_size.x = 360
	sidebar.add_theme_stylebox_override("panel", _box(PANEL, BORDER, 7, 17))
	split.add_child(sidebar)
	tabs = TabContainer.new()
	sidebar.add_child(tabs)
	catalog = CatalogPanel.new()
	catalog.name = "Inspect"
	catalog.filters_changed.connect(_filter_objects)
	catalog.inspect_requested.connect(_inspect_focus)
	catalog.item_chosen.connect(_select_from_catalogue)
	tabs.add_child(catalog)
	var controls := VBoxContainer.new()
	controls.name = "Navigate"
	controls.add_theme_constant_override("separation", 8)
	tabs.add_child(controls)
	constructions = ConstructionPanel.new()
	constructions.name = "Saved builds"
	constructions.builds_updated.connect(func(count: int) -> void:
		chart.saved_build_count = count
		chart.queue_redraw()
	)
	tabs.add_child(constructions)
	system_panel = SystemPanel.new()
	system_panel.name = "System"
	tabs.add_child(system_panel)
	system_panel.host_chosen.connect(func(index: int) -> void: system_view.set_host(index))
	system_view.back_requested.connect(_leave_system)
	system_view.body_selected.connect(system_panel.show_body)
	system_view.frame_changed.connect(system_panel.select_host)
	catalog.open_system_requested.connect(open_system)
	survey_loader = SystemLoader.new()
	survey_loader.loaded.connect(_receive_survey)
	survey_loader.failed.connect(func(_key: String, message: String) -> void:
		catalog.planet_status.text = message
	)
	add_child(survey_loader)
	record_loader = SystemLoader.new()
	record_loader.loaded.connect(_receive_record)
	record_loader.failed.connect(func(key: String, message: String) -> void:
		if key == _record_key and system_open:
			system_view.show_loading(message)
			system_panel.show_loading(message)
	)
	add_child(record_loader)
	flight_loader = SystemLoader.new()
	flight_loader.module = "prototype.galaxy_lab.flight_export"
	flight_loader.loaded.connect(_flight_pack_ready)
	flight_loader.failed.connect(func(_key: String, message: String) -> void:
		flight_status = message
		system_view.status_text = message
		system_panel.facts.text = message
	)
	add_child(flight_loader)
	system_view.fly_requested.connect(fly_here)
	tabs.tab_changed.connect(_tab_changed)
	chart.object_selected.connect(_show_object)
	chart.builds_selected.connect(func() -> void: tabs.current_tab = 2)
	chart.selection_activated.connect(_activate_map_selection)
	region_loader = RegionLoader.new()
	region_loader.loaded.connect(_receive_region)
	region_loader.failed.connect(func(message: String) -> void: catalog.object_status.text = message)
	add_child(region_loader)
	controls.add_child(_label("Journey start", 13, MUTED))
	origin_label = _label("—", 15, INK)
	controls.add_child(origin_label)
	controls.add_child(HSeparator.new())
	controls.add_child(_label("Selected location", 13, MUTED))
	selection_label = _label("Click the map to select a sector", 15, INK)
	controls.add_child(selection_label)
	var route_actions := HBoxContainer.new()
	controls.add_child(route_actions)
	start_button = _button("Use as start", chart.use_selection_as_start)
	start_button.disabled = true
	start_button.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	route_actions.add_child(start_button)
	destination_button = _button("Set next stop", chart.set_destination, true)
	destination_button.disabled = true
	destination_button.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	route_actions.add_child(destination_button)

	controls.add_child(HSeparator.new())
	controls.add_child(_label("Next stop", 13, MUTED))
	route_label = _label("None set", 15, INK)
	controls.add_child(route_label)
	clear_button = _button("Clear next stop", chart.clear_destination)
	clear_button.disabled = true
	controls.add_child(clear_button)

	controls.add_child(HSeparator.new())
	controls.add_child(_label("Find galactic coordinates", 14, MUTED))
	var coordinates := HBoxContainer.new()
	controls.add_child(coordinates)
	coord_x = _coordinate_input("X (kpc)")
	coord_y = _coordinate_input("Y (kpc)")
	coord_z = _coordinate_input("Z (optional)")
	coord_z.tooltip_text = "Height in kiloparsecs. Leave blank to use the disc midplane."
	coordinates.add_child(coord_x)
	coordinates.add_child(coord_y)
	coordinates.add_child(coord_z)
	controls.add_child(_button("Inspect coordinates", _find_coordinates))
	coord_error = _label("", 13, Color("#ffc5a0"))
	controls.add_child(coord_error)
	guide_key = _label("Solid · Fits to measured stars\nDashed · Inferred arm paths", 13, MUTED)
	controls.add_child(guide_key)

	var footer := HBoxContainer.new()
	footer.add_theme_constant_override("separation", 10)
	layout.add_child(footer)
	var help := _label("WASD moves focus · Q/E lowers or raises it · Right-drag orbits · Scroll zooms", 13, MUTED)
	help.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	footer.add_child(help)
	focus_label = _label("", 13, MUTED)
	focus_label.autowrap_mode = TextServer.AUTOWRAP_OFF
	footer.add_child(focus_label)
	metadata = _label("", 13, MUTED)
	metadata.autowrap_mode = TextServer.AUTOWRAP_OFF
	footer.add_child(metadata)


func _box(background: Color, edge: Color, radius: int, padding: int) -> StyleBoxFlat:
	var style := StyleBoxFlat.new()
	style.bg_color = background
	style.border_color = edge
	style.set_border_width_all(1)
	style.set_corner_radius_all(radius)
	style.content_margin_left = padding
	style.content_margin_right = padding
	style.content_margin_top = padding * 0.7
	style.content_margin_bottom = padding * 0.7
	return style


func _label(text: String, font_size: int, color: Color) -> Label:
	var label := Label.new()
	label.text = text
	label.add_theme_font_size_override("font_size", font_size)
	label.add_theme_color_override("font_color", color)
	label.autowrap_mode = TextServer.AUTOWRAP_WORD_SMART
	return label


func _button(text: String, action: Callable, primary: bool = false) -> Button:
	var button := Button.new()
	button.text = text
	button.custom_minimum_size.y = 34
	button.add_theme_stylebox_override("normal", _box(Color("#173b38") if primary else PANEL, BORDER, 5, 10))
	button.add_theme_stylebox_override("hover", _box(Color("#285349") if primary else Color("#1b3747"), BORDER, 5, 10))
	button.add_theme_stylebox_override("pressed", _box(Color("#1c353a"), ACCENT, 5, 10))
	button.add_theme_stylebox_override("disabled", _box(Color("#131e27"), Color("#223342"), 5, 10))
	button.add_theme_color_override("font_color", ACCENT if primary else INK)
	button.pressed.connect(action)
	return button


func _coordinate_input(placeholder: String) -> LineEdit:
	var field := LineEdit.new()
	field.placeholder_text = placeholder
	field.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	field.custom_minimum_size = Vector2(70, 34)
	field.text_submitted.connect(func(_text: String) -> void: _find_coordinates())
	return field


func _fit_galaxy() -> void:
	_leave_system()
	region_loader.cancel_request()
	chart.focus_at(Vector2.ZERO, 1.0)
	if tabs.current_tab == 0:
		catalog.object_filter.select(0)
		catalog.star_filter.select(0)
		chart.set_filters("All objects", "")
		_set_overview_catalogue(chart.picked_pc)


func _inspect_sol() -> void:
	_leave_system()
	tabs.current_tab = 0
	chart.select_point(solar_pc)
	_request_region(solar_pc, 10.0, solar_height)


func _activate_map_selection() -> void:
	if not chart.selected_object.is_empty():
		region_loader.cancel_request()
		chart.focus_at(chart.picked_pc, chart.zoom, float(chart.picked_height_pc))
		return
	tabs.current_tab = 0
	_request_region(chart.picked_pc, catalog.inspection_radius(), chart.picked_height_pc)


func _inspect_focus(radius: float) -> void:
	_request_region(chart.camera_pc, radius, chart.camera_height_pc)


func _request_region(point: Vector2, radius: float, height: Variant) -> void:
	catalog.object_status.text = "Generating %.0f pc region at X %.3f, Y %.3f kpc…" % [
			radius, point.x / 1000, point.y / 1000]
	region_loader.request(seed, point, radius, height)


func _receive_region(data: Dictionary) -> void:
	if int(data["model_version"]) != model_version:
		catalog.object_status.text = "The map and generator versions differ. Rebuild the map data."
		return
	if system_open:
		_held_region = data  # applied when the player returns to the map
		return
	chart.set_region(data)
	catalog.groups = data["groups"]
	catalog.set_catalogue(data)
	_request_survey(data)


func _request_survey(data: Dictionary) -> void:
	var centre: Array = data["centre_pc"]
	_survey_key = "survey|%s|%s|%s|%s|%s" % [seed, centre[0], centre[1], centre[2], data["radius_pc"]]
	_held_survey = {}
	survey_loader.request(_survey_key, PackedStringArray(["survey", "--seed", seed,
			"--centre", String.num(float(centre[0]), 6), String.num(float(centre[1]), 6),
			"--height", String.num(float(centre[2]), 6), "--radius", str(data["radius_pc"])]))


func _receive_survey(key: String, data: Dictionary) -> void:
	if key != _survey_key:
		return
	if system_open:
		_held_survey = data
		return
	chart.set_survey(data)
	catalog.set_survey(data)


func open_system(object: Dictionary) -> void:
	## Open the whole system of a star or companion marker, regenerated from its catalogue position.
	if not object.has("birth_mass"):
		return
	var system_id: String = object.get("system_id", catalog.system_id_of(object))
	var parts := str(object["id"]).split(":")
	_opening_component = int(parts[5]) if parts.size() == 6 else 0
	var pc: Array = object["pc"]
	_record_key = "record|%s|%s" % [seed, system_id]
	_enter_system()
	system_view.show_loading("Generating system %s…" % system_id)
	system_panel.show_loading("Generating system %s…" % system_id)
	record_loader.request(_record_key, PackedStringArray(["record", "--seed", seed, "--system-id", system_id,
			"--pc", String.num(float(pc[0]), 6), String.num(float(pc[1]), 6), String.num(float(pc[2]), 6)]))


func _receive_record(key: String, data: Dictionary) -> void:
	if key != _record_key or not system_open:
		return
	system_panel.set_record(data)
	system_view.set_record(data, _opening_component)
	system_panel.select_host(system_view.host_index)


func fly_here(ship: String) -> void:
	## Export the open system and its neighbours within 35 ly, then open the flight simulator there.
	var record: Dictionary = system_view.record
	if record.is_empty():
		return
	_flight_ship = ship
	var path := ProjectSettings.globalize_path("user://flight_pack.json")
	_flight_key = "flight|%s|%s|%s" % [seed, record["id"], Time.get_ticks_msec()]
	flight_status = "Preparing flight: exporting %s and its neighbours…" % record["id"]
	system_panel.facts.text = flight_status
	var pc: Array = record["pc"]
	flight_loader.request(_flight_key, PackedStringArray(["pack", "--seed", seed, "--system-id", record["id"],
			"--pc", String.num(float(pc[0]), 6), String.num(float(pc[1]), 6), String.num(float(pc[2]), 6),
			"--output", path]))


func _flight_pack_ready(key: String, data: Dictionary) -> void:
	if key != _flight_key:
		return
	var flight_project := ProjectSettings.globalize_path("res://").path_join("../flight").simplify_path()
	var library := flight_project.path_join("../../target/debug/libgx_gd.so").simplify_path()
	if OS.get_name() == "Windows":
		library = flight_project.path_join("../../target/debug/gx_gd.dll").simplify_path()
	if not FileAccess.file_exists(library):
		flight_status = "Build the flight simulator first: cargo build -p gx_gd"
	elif launch_flights:
		var pid := OS.create_process(OS.get_executable_path(), PackedStringArray(["--path", flight_project, "--",
				"--pack", str(data["path"]), "--ship", _flight_ship]))
		flight_status = "Flight opened in a new window (%d systems within 35 ly)" % int(data["systems"]) if pid > 0 \
				else "Could not start the flight simulator"
	else:
		flight_status = "Flight pack ready (%d systems within 35 ly)" % int(data["systems"])
	system_panel.facts.text = flight_status


func _enter_system() -> void:
	tabs.current_tab = tabs.get_tab_idx_from_control(system_panel)
	if system_open:
		return
	system_open = true
	chart.set_process_input(false)
	chart.set_process(false)
	chart._held_focus_keys.clear()
	chart._drag_button = 0
	chart.hide()
	system_view.show()
	system_view.grab_focus()


func _leave_system() -> void:
	if not system_open:
		return
	system_open = false
	_record_key = ""
	record_loader.cancel_request()
	system_view.hide()
	system_view.set_process(false)
	chart.show()
	chart.set_process_input(true)
	tabs.current_tab = 0
	if not _held_region.is_empty():
		var held := _held_region
		_held_region = {}
		_receive_region(held)
	elif not _held_survey.is_empty():
		var survey := _held_survey
		_held_survey = {}
		_receive_survey(_survey_key, survey)


func _filter_objects(layer: String, star_kind: String) -> void:
	if layer == "Saved builds":
		tabs.current_tab = 2
	elif chart.zoom < StarChart.LOCAL_ZOOM and layer == "Stars" and not chart.region.is_empty():
		chart.set_region(chart.region)
		catalog.groups = chart.region["groups"]
		catalog.set_catalogue(chart.region)
	chart.set_filters(layer, star_kind)


func _tab_changed(index: int) -> void:
	if index == 2:
		region_loader.cancel_request()
		chart.set_filters("Saved builds", "")
		if chart.saved_build_count > 0:
			chart.focus_at(solar_pc, 4.0, solar_height)
	elif catalog.object_filter != null:
		if catalog.object_filter.selected == 4:
			catalog.object_filter.select(0)
		catalog._filters_changed()


func _show_object(object: Dictionary) -> void:
	catalog.show_object(object)
	if chart.zoom < StarChart.LOCAL_ZOOM:
		_set_overview_catalogue(chart.picked_pc)


func _select_from_catalogue(object: Dictionary) -> void:
	chart.select_catalogue_object(object)
	var pc: Array = object["pc"]
	var point := Vector2(float(pc[0]), float(pc[1]))
	var height := float(pc[2])
	if not Rect2(Vector2.ZERO, chart.size).has_point(chart.to_screen(point, height)):
		chart.focus_at(point, chart.zoom, height)


func _set_overview_catalogue(point: Vector2) -> void:
	var nearby: Array = []
	var nearby_nebulae: Array = []
	var height := float(chart.picked_height_pc) if chart.picked_height_pc != null else (
			solar_height if point.is_equal_approx(solar_pc) else 0.0)
	var focus := Vector3(point.x, point.y, height)
	var clusters := 0
	for group: Dictionary in chart.group_catalogue:
		clusters += int(group["kind"] == "Compact cluster")
		var pc: Array = group["pc"]
		var centre := Vector2(float(pc[0]), float(pc[1]))
		if centre.distance_squared_to(point) <= 1250.0 * 1250.0:
			nearby.append(group)
	for nebula: Dictionary in chart.nebula_catalogue:
		var pc: Array = nebula["pc"]
		if Vector3(float(pc[0]), float(pc[1]), float(pc[2])).distance_squared_to(focus) <= 1250.0 * 1250.0:
			nearby_nebulae.append(nebula)
	var sector := chart.light_sectors.sector_at(focus)
	catalog.set_overview(nearby, clusters, chart.group_catalogue.size() - clusters, nearby_nebulae, sector)
	if halo_sample_fraction > 0:
		catalog.object_status.text += "\nStellar halo · %.1f%% of overview points" % (100.0 * halo_sample_fraction)


func _set_guides(enabled: bool) -> void:
	chart.guides_visible = enabled
	guide_key.visible = enabled
	chart.queue_redraw()


func _find_coordinates() -> void:
	var entered_x := coord_x.text.strip_edges()
	var entered_y := coord_y.text.strip_edges()
	var entered_z := coord_z.text.strip_edges()
	if not entered_x.is_valid_float() or not entered_y.is_valid_float():
		coord_error.text = "Enter X and Y in kiloparsecs."
		return
	var height: Variant = null
	if not entered_z.is_empty():
		if not entered_z.is_valid_float() or absf(float(entered_z)) > 20.0:
			coord_error.text = "Enter a height from −20 to 20 kpc or leave Z blank."
			return
		height = float(entered_z) * 1000.0
	var point := Vector2(float(entered_x), float(entered_y)) * 1000
	if not chart.select_point(point, height):
		coord_error.text = "Choose a sector within the map boundary."
		return
	coord_error.text = ""
	_leave_system()
	tabs.current_tab = 0
	_request_region(point, catalog.inspection_radius(), height)
	chart.grab_focus()


func _describe_sector(index: Vector2i) -> String:
	var centre := chart.sector_centre(index)
	return "Sector %d, %d\n%.3f, %.3f kpc" % [index.x, index.y, centre.x / 1000, centre.y / 1000]


func _refresh_navigation() -> void:
	measurement_picker.select(1 if chart.measure_from_start else 0)
	var origin := chart.origin_pc
	origin_label.text = "%s · X %.3f, Y %.3f, Z %.3f kpc" % [
			chart.origin_name, origin.x / 1000, origin.y / 1000, chart.origin_height_pc / 1000]
	if chart.selected != null:
		_refresh_selected_distance()
		start_button.disabled = false
		destination_button.disabled = false
	if chart.destination == null:
		route_label.text = "None set"
		clear_button.disabled = true
		return
	var target := _describe_sector(chart.destination)
	if not chart.destination_kind.is_empty():
		target = "%s · %.3f, %.3f kpc" % [
				chart.destination_kind, chart.destination_pc.x / 1000, chart.destination_pc.y / 1000]
	elif chart.destination_height != null:
		target += "\nZ %.3f kpc" % (float(chart.destination_height) / 1000)
	var height: float = chart.origin_height_pc if chart.destination_height == null else float(chart.destination_height)
	var leg: Vector3 = chart.leg_distances(chart.destination_pc, height)
	route_label.text = "%s\n%s lateral · %s vertical\n%s direct" % [target, StarChart.distance_label(leg.x),
			StarChart.height_label(leg.y), StarChart.distance_label(leg.z)]
	clear_button.disabled = false


func _refresh_selected_distance() -> void:
	if chart.selected_object.is_empty():
		selection_label.text = _describe_sector(chart.selected)
		return
	var position: Array = chart.selected_object["pc"]
	var distance := chart.measured_distances(chart.picked_pc, float(position[2]))
	selection_label.text = "%s\nX %.2f · Y %.2f · Z %.2f pc\n%s to selection · %s direct\n%s lateral · %s vertical" % [
			chart.selected_object["kind"], position[0], position[1], position[2], chart.measurement_reference_label(),
			StarChart.distance_label(distance.z), StarChart.distance_label(distance.x), StarChart.height_label(distance.y)]


func _refresh_focus() -> void:
	if selection_label != null and not chart.measure_from_start and not chart.selected_object.is_empty():
		_refresh_selected_distance()
	if focus_label != null:
		if chart.zoom >= StarChart.LOCAL_ZOOM:
			focus_label.text = "Focus %.1f, %.1f, %.1f pc" % [chart.camera_pc.x, chart.camera_pc.y, chart.camera_height_pc]
			if catalog.catalogue.is_empty() and not chart.region.is_empty():
				catalog.groups = chart.region["groups"]
				catalog.set_catalogue(chart.region)
		else:
			focus_label.text = "Focus %.3f, %.3f, %.3f kpc" % [
					chart.camera_pc.x / 1000, chart.camera_pc.y / 1000, chart.camera_height_pc / 1000]
			if not catalog.catalogue.is_empty():
				_set_overview_catalogue(chart.picked_pc)
