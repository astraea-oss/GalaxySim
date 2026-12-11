extends Control

signal navigation_changed
signal object_selected(object: Dictionary)
signal builds_selected
signal selection_activated
signal camera_orbited
signal focus_changed

const GalaxySpace = preload("res://galaxy_space.gd")
const SectorIndex = preload("res://sector_index.gd")

const BACKGROUND := Color("#08121b")
const GRID := Color("#203847")
const INK := Color("#dae9ef")
const MUTED := Color("#8eafbf")
const TARGET := Color("#ffce86")
const ORIGIN := Color("#82e9c2")
const NEBULA := Color("#ec89b7")
const FITTED := Color("#78bfe5")
const ROGUE := Color("#9fb4c8")
const INFERRED := Color("#7895a6")
const OLD_STAR_COLORS := [Color("#284557"), Color("#385d70"), Color("#648192"), Color("#a6b9bf")]
const YOUNG_STAR_COLORS := [Color("#91d5ef"), Color("#f0deaf")]
const STAR_COLORS := {"O": Color("#85bcff"), "B": Color("#a4d9ff"), "A": Color("#d3ecff"),
		"F": Color("#e8f5ff"), "G": Color("#ffe7a6"), "K": Color("#ffc486"), "M": Color("#f78b79"),
		"L": Color("#ce83a3"), "Brown dwarf": Color("#c290bd"), "White dwarf": Color("#e3faff"),
		"Black hole": Color("#b49cf2"), "Neutron star": Color("#a4a6ff")}
const MIN_ZOOM := 1.0
const MAX_ZOOM := 12000.0
const LOCAL_ZOOM := 120.0
const DEFAULT_YAW := 28.0
const DEFAULT_TILT := 45.0
const MAX_HEIGHT_PC := 20000.0
const FOCUS_KEYS := [KEY_W, KEY_A, KEY_S, KEY_D, KEY_Q, KEY_E]

var overview_radius := 22000.0
var sector_size := 250.0
var origin_pc := Vector2.ZERO
var origin_height_pc := 0.0
var origin_name := "Sol"
var sol_pc := Vector2.ZERO
var sol_height_pc := 0.0
var camera_pc := Vector2.ZERO
var camera_height_pc := 0.0
var orbit_yaw := DEFAULT_YAW
var orbit_tilt := DEFAULT_TILT
var zoom := MIN_ZOOM
var selected: Variant
var destination: Variant
var destination_pc := Vector2.ZERO
var destination_kind := ""
var destination_height: Variant
var measure_from_start := false
var guides_visible := true
var selected_object: Dictionary = {}
var picked_pc := Vector2.ZERO
var picked_height_pc: Variant
var group_catalogue: Array = []
var nebula_catalogue: Array = []
var bright_catalogue: Array = []
var light_sectors: SectorIndex
var region: Dictionary = {}
var survey: Dictionary = {}
var layer_filter := "All objects"
var star_filter := ""
var saved_build_count := 0
var _visible_stars: Array[Dictionary] = []

var _drag_button := 0
var _panning := false
var _held_focus_keys: Dictionary = {}
var _loaded := false
var _glow: ImageTexture
var _space: GalaxySpace
var _basis := Basis.IDENTITY
var _fitted: Array[PackedVector2Array] = []
var _inferred: Array[PackedVector2Array] = []
var _bar := PackedVector2Array()
var _far_maser := Vector2.ZERO


func _ready() -> void:
	focus_mode = Control.FOCUS_ALL
	mouse_filter = Control.MOUSE_FILTER_STOP
	clip_contents = true
	_space = GalaxySpace.new()
	add_child(_space)
	resized.connect(_sync_view)
	set_process(false)
	_sync_view()


func set_galaxy(data: Dictionary) -> void:
	overview_radius = float(data["radius_pc"])
	sector_size = float(data["sector_pc"])
	origin_pc = _read_point(data["sun_pc"])
	origin_height_pc = float(data.get("sun_height_pc", 0))
	sol_pc = origin_pc
	sol_height_pc = origin_height_pc
	picked_pc = origin_pc
	_far_maser = _read_point(data["far_maser_pc"])
	_bar = _read_path(data["bar_pc"])
	for ridge: Dictionary in data["arms"]:
		_fitted.append(_read_path(ridge["points_pc"]))
	for ridge: Dictionary in data["continuations"]:
		_inferred.append(_read_path(ridge["points_pc"]))
	_glow = _make_glow(data)
	var cloud_positions := PackedVector3Array()
	var cloud_colors := PackedColorArray()
	for row: Array in data["cloud_pc"]:
		cloud_positions.append(GalaxySpace.world_point(_read_point(row), float(row[2])))
		cloud_colors.append(OLD_STAR_COLORS[int(row[3])])
	_space.set_layer("cloud", cloud_positions, cloud_colors, 2.1)
	group_catalogue = data["groups"]
	var clusters := PackedVector3Array()
	var cluster_colors := PackedColorArray()
	var associations := PackedVector3Array()
	var association_colors := PackedColorArray()
	for group: Dictionary in group_catalogue:
		var pc: Array = group["pc"]
		var position := GalaxySpace.world_point(_read_point(pc), float(pc[2]))
		if group["kind"] == "Association":
			associations.append(position)
			association_colors.append(YOUNG_STAR_COLORS[1])
		else:
			clusters.append(position)
			cluster_colors.append(YOUNG_STAR_COLORS[0])
	_space.set_layer("clusters", clusters, cluster_colors, 3.4)
	_space.set_layer("associations", associations, association_colors, 2.3)
	nebula_catalogue = data.get("nebulae", [])
	light_sectors = SectorIndex.new(data.get("sector_index", {}))
	bright_catalogue = light_sectors.bright_stars()
	_set_object_layer("nebulae", nebula_catalogue, 6.0)
	_set_object_layer("bright", bright_catalogue, 4.8)
	_loaded = true
	_sync_view()


func _read_point(row: Array) -> Vector2:
	return Vector2(float(row[0]), float(row[1]))


func _read_path(rows: Array) -> PackedVector2Array:
	var points := PackedVector2Array()
	for row: Array in rows:
		points.append(_read_point(row))
	return points


func _make_glow(data: Dictionary) -> ImageTexture:
	var grid := int(data["grid_size"])
	var values := Marshalls.base64_to_raw(data["glow"])
	var image := Image.create_empty(grid, grid, false, Image.FORMAT_RGBA8)
	for row in grid:
		for col in grid:
			var weight := float(values[row * grid + col]) / 255.0
			image.set_pixel(col, row, Color(0.20, 0.40, 0.53, pow(weight, 1.8) * 0.62))
	return ImageTexture.create_from_image(image)


func sector_at(point_pc: Vector2) -> Vector2i:
	return Vector2i(floori(point_pc.x / sector_size), floori(point_pc.y / sector_size))


func sector_centre(index: Vector2i) -> Vector2:
	return (Vector2(index) + Vector2(0.5, 0.5)) * sector_size


func select_point(point_pc: Vector2, height_pc: Variant = null) -> bool:
	if not _loaded or not point_pc.is_finite() or point_pc.length() > overview_radius:
		return false
	if height_pc != null and (not is_finite(float(height_pc)) or absf(float(height_pc)) > MAX_HEIGHT_PC):
		return false
	var index := sector_at(point_pc)
	if sector_centre(index).length() > overview_radius:
		return false
	selected = index
	picked_pc = point_pc
	picked_height_pc = height_pc
	selected_object = {}
	navigation_changed.emit()
	object_selected.emit(selected_object)
	queue_redraw()
	return true


func select_catalogue_object(object: Dictionary) -> void:
	var point := _read_point(object["pc"])
	var index := sector_at(point)
	selected = index
	picked_pc = point
	picked_height_pc = object["pc"][2]
	selected_object = object
	navigation_changed.emit()
	object_selected.emit(object)
	_sync_view()


func set_filters(layer: String, kind: String) -> void:
	layer_filter = layer
	star_filter = kind
	_refresh_star_markers()
	if not selected_object.is_empty():
		var shown := _object_displayed(selected_object)
		if not shown:
			selected_object = {}
			navigation_changed.emit()
			object_selected.emit(selected_object)
	_sync_view()


func set_region(data: Dictionary) -> void:
	region = data
	survey = {}
	_refresh_star_markers()
	var centre := _read_point(data["centre_pc"])
	focus_at(centre, 0.92 * overview_radius / float(data["radius_pc"]), float(data["centre_pc"][2]))


func _refresh_star_markers() -> void:
	_visible_stars.clear()
	if layer_filter == "Bright stars":
		_visible_stars.assign(region.get("bright_stars", []))
	elif layer_filter == "Planetary systems":
		_visible_stars.assign(survey.get("planetary_systems", []))
	elif layer_filter == "Notable systems":
		_visible_stars.assign(survey.get("notable_systems", []))
	elif layer_filter in ["All objects", "Stars"]:
		for star: Dictionary in region.get("stars", []):
			if star_filter.is_empty() or star["kind"] == star_filter:
				_visible_stars.append(star)
	_set_object_layer("stars", _visible_stars, 3.8)
	_set_object_layer("rogues", survey.get("rogues", []), 2.6)


func set_survey(data: Dictionary) -> void:
	survey = data
	_refresh_star_markers()
	_sync_view()


func _set_object_layer(key: String, objects: Array, diameter: float) -> void:
	var positions := PackedVector3Array()
	var colors := PackedColorArray()
	var sizes := PackedFloat32Array()
	for object: Dictionary in objects:
		var pc: Array = object["pc"]
		positions.append(GalaxySpace.world_point(_read_point(pc), float(pc[2])))
		colors.append(NEBULA if key == "nebulae" else ROGUE if key == "rogues" else STAR_COLORS.get(object["kind"], Color("#ccc7d7")))
		var light: Variant = object.get("luminosity")
		var factor := clampf(1.0 + 0.2 * log(1.0 + float(light)) if light != null else 1.0, 1.0, 2.2)
		sizes.append(factor)
	_space.set_layer(key, positions, colors, diameter, sizes)


func _object_displayed(object: Dictionary) -> bool:
	if object.has("rogue"):
		return zoom >= LOCAL_ZOOM and layer_filter == "Rogue planets"
	if object.has("ionizing_stars"):
		return layer_filter == "Nebulae"
	if object.has("birth_mass"):
		if zoom >= LOCAL_ZOOM:
			return object in _visible_stars
		return layer_filter == "Bright stars" and object in bright_catalogue
	return _group_displayed(object)


func _group_displayed(group: Dictionary) -> bool:
	return layer_filter == "All objects" or (layer_filter == "Associations" and group["kind"] == "Association") \
			or (layer_filter == "Compact clusters" and group["kind"] == "Compact cluster")


func _pick_marker(pixel: Vector2) -> bool:
	var nearest := 100.0
	var nearest_depth := -INF
	var result: Dictionary = {}
	if layer_filter == "Saved builds" and saved_build_count > 0:
		if pixel.distance_squared_to(to_screen(sol_pc, sol_height_pc)) <= 210.0:
			builds_selected.emit()
			return true
		return false
	var local := zoom >= LOCAL_ZOOM
	var candidates: Array
	match layer_filter:
		"Nebulae": candidates = region.get("nebulae", []) if local else nebula_catalogue
		"Bright stars": candidates = _visible_stars if local else bright_catalogue
		"Rogue planets": candidates = survey.get("rogues", []) if local else []
		_: candidates = _visible_stars + region.get("groups", []) if local else group_catalogue
	for object: Dictionary in candidates:
		if not object.has("birth_mass") and not object.has("ionizing_stars") and not object.has("rogue") \
				and not _group_displayed(object):
			continue
		var pc: Array = object["pc"]
		var depth := GalaxySpace.world_point(_read_point(pc), float(pc[2])).dot(_basis.z)
		var distance := pixel.distance_squared_to(to_screen(_read_point(pc), float(pc[2])))
		if distance < 100.0 and (distance < nearest - 1.5 or (absf(distance - nearest) <= 1.5 and depth > nearest_depth)):
			nearest = distance
			nearest_depth = depth
			result = object
	if result.is_empty():
		return false
	select_catalogue_object(result)
	return true


func set_origin(point_pc: Vector2) -> void:
	if point_pc.is_finite() and point_pc.length() <= overview_radius:
		origin_pc = point_pc
		navigation_changed.emit()
		queue_redraw()


func use_selection_as_start() -> void:
	if selected == null:
		return
	origin_pc = picked_pc
	origin_height_pc = float(picked_height_pc) if picked_height_pc != null else 0.0
	origin_name = "Selected point" if selected_object.is_empty() else str(selected_object["kind"])
	measure_from_start = true
	if destination != null and destination_pc.is_equal_approx(origin_pc):
		var end_height := float(destination_height) if destination_height != null else origin_height_pc
		if is_equal_approx(end_height, origin_height_pc):
			clear_destination()
	focus_at(origin_pc, zoom, origin_height_pc)
	navigation_changed.emit()


func set_destination() -> void:
	if selected != null:
		destination = selected
		destination_pc = sector_centre(destination) if selected_object.is_empty() else picked_pc
		destination_kind = str(selected_object.get("kind", ""))
		destination_height = picked_height_pc
		measure_from_start = true
		navigation_changed.emit()
		queue_redraw()


func clear_destination() -> void:
	destination = null
	destination_kind = ""
	destination_height = null
	navigation_changed.emit()
	queue_redraw()


func distance_to_destination() -> float:
	if destination == null:
		return 0.0
	return leg_distances(destination_pc, _height_for_leg(destination_height)).z


func leg_distances(point: Vector2, height_pc: float) -> Vector3:
	return _distances_from(Vector3(origin_pc.x, origin_pc.y, origin_height_pc), point, height_pc)


func set_measure_from_start(enabled: bool) -> void:
	measure_from_start = enabled
	navigation_changed.emit()
	queue_redraw()


func measurement_reference_label() -> String:
	return "Journey start" if measure_from_start else "Grid centre"


func _measurement_origin() -> Vector3:
	return Vector3(origin_pc.x, origin_pc.y, origin_height_pc) if measure_from_start \
			else Vector3(camera_pc.x, camera_pc.y, camera_height_pc)


func measured_distances(point: Vector2, height_pc: float) -> Vector3:
	return _distances_from(_measurement_origin(), point, height_pc)


static func _distances_from(reference: Vector3, point: Vector2, height_pc: float) -> Vector3:
	var lateral := Vector2(reference.x, reference.y).distance_to(point)
	var vertical := height_pc - reference.z
	return Vector3(lateral, vertical, Vector2(lateral, vertical).length())


static func distance_label(pc: float) -> String:
	return "%.2f kpc" % (pc / 1000) if absf(pc) >= 1000.0 else "%.2f pc" % pc


static func height_label(pc: float) -> String:
	if is_zero_approx(pc):
		return distance_label(0.0)
	return ("+" if pc > 0 else "−") + distance_label(absf(pc))


func _height_for_leg(height: Variant) -> float:
	return origin_height_pc if height == null else float(height)


func focus_at(point_pc: Vector2, new_zoom: float, height_pc: float = 0.0) -> void:
	camera_pc = point_pc
	camera_height_pc = height_pc
	zoom = clampf(new_zoom, MIN_ZOOM, MAX_ZOOM)
	_sync_view()
	focus_changed.emit()


func set_view_angles(yaw_degrees: float, tilt_degrees: float) -> void:
	orbit_yaw = wrapf(yaw_degrees, -180.0, 180.0)
	# Polar angle on the viewing sphere. The equator is the edge-on view.
	orbit_tilt = clampf(tilt_degrees, 0.0, 180.0)
	_sync_view()


func _sync_view() -> void:
	if _space == null:
		return
	var yaw := deg_to_rad(orbit_yaw)
	var tilt := deg_to_rad(orbit_tilt)
	var right := Vector3(cos(yaw), 0, sin(yaw))
	var north := Vector3(sin(yaw), 0, -cos(yaw))
	var up := north * cos(tilt) + Vector3.UP * sin(tilt)
	_basis = Basis(right, up, right.cross(up)).orthonormalized()
	var local := zoom >= LOCAL_ZOOM
	_space.set_layer_visible("cloud", not local and layer_filter == "All objects")
	_space.set_layer_visible("clusters", not local and layer_filter in ["All objects", "Compact clusters"])
	_space.set_layer_visible("associations", not local and layer_filter in ["All objects", "Associations"])
	_space.set_layer_visible("stars", local and layer_filter in ["All objects", "Stars", "Bright stars", "Planetary systems",
			"Notable systems"])
	_space.set_layer_visible("rogues", local and layer_filter == "Rogue planets")
	_space.set_layer_visible("nebulae", not local and layer_filter == "Nebulae")
	_space.set_layer_visible("bright", not local and layer_filter == "Bright stars")
	_space.set_camera(size, _scale(), GalaxySpace.world_point(camera_pc, camera_height_pc), _basis, local)
	queue_redraw()


func zoom_at(pixel: Vector2, factor: float) -> void:
	var anchor := _view_plane_offset(pixel)
	zoom = clampf(zoom * factor, MIN_ZOOM, MAX_ZOOM)
	_pan_by_world(anchor - _view_plane_offset(pixel))


func _pan_by_world(offset: Vector3) -> void:
	camera_pc = (camera_pc + Vector2(offset.x, -offset.z)).limit_length(overview_radius)
	camera_height_pc = clampf(camera_height_pc + offset.y, -MAX_HEIGHT_PC, MAX_HEIGHT_PC)
	_sync_view()
	focus_changed.emit()


func _scale() -> float:
	return maxf(0.00001, minf(size.x, size.y) * 0.44 * zoom / overview_radius)


func to_screen(point_pc: Vector2, height_pc: float = 0.0) -> Vector2:
	var offset := GalaxySpace.world_point(point_pc - camera_pc, height_pc - camera_height_pc)
	return size * 0.5 + Vector2(offset.dot(_basis.x), -offset.dot(_basis.y)) * _scale()


func _view_plane_offset(pixel: Vector2) -> Vector3:
	var offset := (pixel - size * 0.5) / _scale()
	return _basis.x * offset.x - _basis.y * offset.y


func _pick_coordinates(pixel: Vector2) -> Vector3:
	var point := GalaxySpace.world_point(camera_pc, camera_height_pc) + _view_plane_offset(pixel)
	# Near edge-on, pick in the camera's focal plane so that selecting empty
	# space still works without an unstable intersection with the disc.
	if absf(_basis.z.y) >= 0.15:
		var height := camera_height_pc if zoom >= LOCAL_ZOOM else 0.0
		point += _basis.z * ((height - point.y) / _basis.z.y)
	return Vector3(point.x, -point.z, point.y)


func from_screen(pixel: Vector2) -> Vector2:
	var point := _pick_coordinates(pixel)
	return Vector2(point.x, point.y)


func _input(event: InputEvent) -> void:
	if not _loaded or not event is InputEventKey:
		return
	var key: Key = event.physical_keycode if event.physical_keycode != 0 else event.keycode
	if key not in FOCUS_KEYS:
		return
	var owner := get_viewport().gui_get_focus_owner()
	if not event.pressed:
		_held_focus_keys.erase(key)
		set_process(not _held_focus_keys.is_empty())
	if owner is LineEdit or owner is TextEdit:
		return
	if event.pressed:
		_held_focus_keys[key] = true
		set_process(true)
	get_viewport().set_input_as_handled()


func _notification(what: int) -> void:
	if what == NOTIFICATION_APPLICATION_FOCUS_OUT:
		_held_focus_keys.clear()
		set_process(false)


func _process(delta: float) -> void:
	var owner := get_viewport().gui_get_focus_owner()
	if owner is LineEdit or owner is TextEdit:
		return
	var movement := Vector3(
			int(_held_focus_keys.has(KEY_D)) - int(_held_focus_keys.has(KEY_A)),
			int(_held_focus_keys.has(KEY_E)) - int(_held_focus_keys.has(KEY_Q)),
			int(_held_focus_keys.has(KEY_W)) - int(_held_focus_keys.has(KEY_S)))
	if movement.is_zero_approx():
		return
	var north := _basis.x.cross(Vector3.UP) * -1.0
	var direction := (_basis.x * movement.x + Vector3.UP * movement.y + north * movement.z).normalized()
	var speed := 0.32 * minf(size.x, size.y) / _scale()
	if Input.is_key_pressed(KEY_SHIFT):
		speed *= 0.25
	_pan_by_world(direction * speed * delta)


func _gui_input(event: InputEvent) -> void:
	if not _loaded:
		return
	if event is InputEventMouseButton:
		if event.button_index in [MOUSE_BUTTON_RIGHT, MOUSE_BUTTON_MIDDLE]:
			if event.pressed:
				_drag_button = event.button_index
				_panning = event.button_index == MOUSE_BUTTON_MIDDLE or event.shift_pressed
			elif _drag_button == event.button_index:
				_drag_button = 0
			accept_event()
		elif event.pressed and event.button_index == MOUSE_BUTTON_LEFT:
			grab_focus()
			var picked := _pick_marker(event.position)
			if not picked:
				var point := _pick_coordinates(event.position)
				var height: Variant = point.z if zoom >= LOCAL_ZOOM or absf(_basis.z.y) < 0.15 else null
				picked = select_point(Vector2(point.x, point.y), height)
			if picked and event.double_click and layer_filter != "Saved builds":
				selection_activated.emit()
			accept_event()
		elif event.pressed and event.button_index in [MOUSE_BUTTON_WHEEL_UP, MOUSE_BUTTON_WHEEL_DOWN]:
			var anchor: Vector2 = event.position if event.ctrl_pressed else size * 0.5
			zoom_at(anchor, 1.24 if event.button_index == MOUSE_BUTTON_WHEEL_UP else 1.0 / 1.24)
			accept_event()
	elif event is InputEventMouseMotion and _drag_button != 0:
		if _panning:
			_pan_by_world(-_view_plane_offset(size * 0.5 + event.relative))
		else:
			set_view_angles(orbit_yaw + event.relative.x * 0.32,
					orbit_tilt - event.relative.y * 0.32)
			camera_orbited.emit()
		accept_event()
	elif event is InputEventKey and event.pressed and not event.echo:
		if event.keycode in [KEY_EQUAL, KEY_PLUS, KEY_MINUS]:
			zoom_at(size * 0.5, 1.24 if event.keycode != KEY_MINUS else 1.0 / 1.24)
			accept_event()
		elif event.keycode == KEY_HOME:
			focus_at(origin_pc, 6.0, origin_height_pc)
			accept_event()


func _draw() -> void:
	draw_rect(Rect2(Vector2.ZERO, size), BACKGROUND)
	if not _loaded:
		return
	var scale := _scale()
	var centre := to_screen(Vector2.ZERO)
	if zoom < LOCAL_ZOOM:
		if layer_filter == "All objects":
			_draw_glow()
		if guides_visible and absf(_basis.z.y) > 0.025:
			_draw_guides()
	elif not region.is_empty():
		_draw_region(scale)
	_draw_range_rings(scale)

	draw_texture_rect(_space.get_texture(), Rect2(Vector2.ZERO, size), false)
	if zoom >= LOCAL_ZOOM:
		if layer_filter == "Nebulae":
			for nebula: Dictionary in region.get("nebulae", []):
				var pc: Array = nebula["pc"]
				var pixel := to_screen(_read_point(pc), float(pc[2]))
				var radius := maxf(3.0, float(nebula["radius_pc"]) * scale)
				draw_circle(pixel, radius, Color(NEBULA, 0.10), true, -1.0, true)
				draw_arc(pixel, radius, 0.0, TAU, 64, Color(NEBULA, 0.70), 1.0, true)
				draw_circle(pixel, 2.5, NEBULA, true, -1.0, true)
		for group: Dictionary in region.get("groups", []):
			if _group_displayed(group):
				var pc: Array = group["pc"]
				var color: Color = YOUNG_STAR_COLORS[int(group["kind"] == "Association")]
				_draw_marker(to_screen(_read_point(pc), float(pc[2])), group["kind"], color)
	var stop_height := _height_for_leg(destination_height)
	var has_object := not selected_object.is_empty()
	var is_next_stop := has_object and destination != null \
			and destination_pc.distance_squared_to(picked_pc) < 0.000001 \
			and absf(float(picked_height_pc) - stop_height) < 0.001
	if is_next_stop or (not has_object and destination != null):
		_draw_measurement(destination_pc, stop_height, "Next stop", TARGET)
	elif has_object:
		_draw_measurement(picked_pc, float(picked_height_pc), selected_object["kind"], FITTED)
		if destination != null:
			_draw_marker(to_screen(destination_pc, stop_height), "Next stop", TARGET)
	elif selected != null and zoom < LOCAL_ZOOM:
		_draw_sector(selected)
	if layer_filter == "Saved builds" and saved_build_count > 0:
		_draw_marker(to_screen(sol_pc, sol_height_pc), "Sol · %d saved builds" % saved_build_count, TARGET)
	elif measure_from_start or (not has_object and destination == null):
		_draw_marker(to_screen(origin_pc, origin_height_pc), "Journey start", ORIGIN)
	_draw_marker(centre, "Galactic centre", INK)
	_draw_focus_marker()
	_draw_scale(scale)
	_draw_axes()


func _draw_glow() -> void:
	var strength := absf(_basis.z.y)
	if strength <= 0.15:
		return
	var r := overview_radius
	var corners := PackedVector2Array([
			to_screen(Vector2(-r, r)), to_screen(Vector2(r, r)),
			to_screen(Vector2(r, -r)), to_screen(Vector2(-r, -r))])
	var uv := PackedVector2Array([Vector2.ZERO, Vector2.RIGHT, Vector2.ONE, Vector2.DOWN])
	draw_polygon(corners, PackedColorArray([Color(1, 1, 1, strength)]), uv, _glow)


func _draw_sector(index: Vector2i) -> void:
	var half := sector_size * 0.5
	var pc := sector_centre(index)
	var height := float(picked_height_pc) if picked_height_pc != null else 0.0
	var corners := PackedVector2Array([
			to_screen(pc + Vector2(-half, -half), height), to_screen(pc + Vector2(half, -half), height),
			to_screen(pc + Vector2(half, half), height), to_screen(pc + Vector2(-half, half), height)])
	if absf(_basis.z.y) > 0.01:
		draw_colored_polygon(corners, Color(1, 0.81, 0.53, 0.12))
	corners.append(corners[0])
	draw_polyline(corners, TARGET, 1.4, true)


func _draw_range_rings(scale: float) -> void:
	var raw_step := 68.0 / scale
	var magnitude := pow(10.0, floorf(log(raw_step) / log(10.0)))
	var unit := raw_step / magnitude
	var step := magnitude
	if unit >= 7.5:
		step *= 10.0
	elif unit >= 3.5:
		step *= 5.0
	elif unit >= 1.5:
		step *= 2.0

	var centre := _range_centre()
	var visibility := smoothstep(0.0, 0.14, absf(_basis.z.y))
	var limit := _basis.x * step * 6.0
	# All rings share the same horizontal plane, even when seen edge-on.
	if visibility < 1.0:
		draw_line(_project_world(centre - limit), _project_world(centre + limit),
				Color(0.24, 0.41, 0.49, 0.65 * (1.0 - visibility)), 1.2, true)
	if visibility <= 0.001:
		return
	var ring_color := Color("#315262")
	ring_color.a = visibility * 0.8
	var label_color := Color(MUTED, visibility)
	var font := get_theme_default_font()
	for index in range(1, 7):
		var radius := index * step
		draw_polyline(_range_ring(centre, radius), ring_color, 1.0, true)
		var label_at := _project_world(centre + _basis.x * radius) + Vector2(4, -6)
		if Rect2(Vector2(8, 8), size - Vector2(16, 26)).has_point(label_at):
			draw_string(font, label_at, distance_label(radius), HORIZONTAL_ALIGNMENT_LEFT, -1, 12, label_color)


func _range_centre() -> Vector3:
	var reference := _measurement_origin()
	return GalaxySpace.world_point(Vector2(reference.x, reference.y), reference.z)


func _range_ring(centre: Vector3, radius: float) -> PackedVector2Array:
	var points := PackedVector2Array()
	for index in range(97):
		var angle := float(index) * TAU / 96.0
		points.append(_project_world(centre + Vector3(cos(angle), 0, sin(angle)) * radius))
	return points


func _project_world(point: Vector3) -> Vector2:
	return to_screen(Vector2(point.x, -point.z), point.y)


func _draw_focus_marker() -> void:
	var pixel := size * 0.5
	for axis: Vector2 in [Vector2.RIGHT, Vector2.DOWN]:
		for sign in [-1, 1]:
			draw_line(pixel + axis * 4.0 * sign, pixel + axis * 10.0 * sign, MUTED, 1.2, true)


func _draw_region(scale: float) -> void:
	var pc: Array = region["centre_pc"]
	var pixel := to_screen(_read_point(pc), float(pc[2]))
	var radius := float(region["radius_pc"]) * scale
	draw_circle(pixel, radius, Color("#0b1721"), true, -1.0, true)
	draw_arc(pixel, radius, 0.0, TAU, 128, GRID, 1.0, true)


static func _range_arc_offsets(target: Vector3) -> PackedVector3Array:
	var lateral := Vector2(target.x, target.z)
	var radius := target.length()
	var points := PackedVector3Array()
	if radius == 0.0 or target.y == 0.0:
		return points
	var bearing := Vector3.RIGHT if lateral.is_zero_approx() \
			else Vector3(target.x, 0, target.z).normalized()
	var elevation := atan2(target.y, lateral.length())
	for index in range(25):
		var angle := elevation * float(index) / 24.0
		points.append(radius * (bearing * cos(angle) + Vector3.UP * sin(angle)))
	points[points.size() - 1] = target
	return points


func _draw_measurement(point: Vector2, height: float, target_name: String, color: Color) -> void:
	var reference := _measurement_origin()
	var centre := _range_centre()
	var offset := GalaxySpace.world_point(point - Vector2(reference.x, reference.y), height - reference.z)
	var radius := offset.length()
	var distance := distance_label(radius)
	if radius * _scale() >= 1.0:
		var arc := PackedVector2Array()
		for position: Vector3 in _range_arc_offsets(offset):
			arc.append(_project_world(centre + position))
		if not arc.is_empty():
			draw_polyline(arc, color, 2.1, true)
			draw_circle(arc[0], 2.6, color, true, -1.0, true)

	_draw_marker(to_screen(point, height), "%s · %s" % [target_name, distance], color)
	var from_to := "%s → %s" % [measurement_reference_label(), target_name]
	var headline := "%s direct" % distance
	var font := get_theme_default_font()
	var width := maxf(font.get_string_size(from_to, HORIZONTAL_ALIGNMENT_LEFT, -1, 13).x,
			font.get_string_size(headline, HORIZONTAL_ALIGNMENT_LEFT, -1, 16).x) + 24.0
	draw_rect(Rect2(11, 11, width, 49), Color(0.035, 0.07, 0.11, 0.94))
	draw_string(font, Vector2(21, 28), from_to, HORIZONTAL_ALIGNMENT_LEFT, -1, 13, MUTED)
	draw_string(font, Vector2(21, 48), headline, HORIZONTAL_ALIGNMENT_LEFT, -1, 16, INK)


func _draw_axes() -> void:
	var origin := size - Vector2(48, 41)
	var font := get_theme_default_font()
	draw_circle(origin, 27, BACKGROUND, true, -1.0, true)
	for axis: Array in [[Vector3.RIGHT, "X", Color("#e99989")],
			[Vector3.FORWARD, "Y", ORIGIN], [Vector3.UP, "Z", FITTED]]:
		var vector: Vector3 = axis[0]
		var direction := Vector2(vector.dot(_basis.x), -vector.dot(_basis.y))
		if direction.length() < 0.21:
			continue
		var tip := origin + direction * 24.0
		draw_line(origin, tip, axis[2], 1.5, true)
		draw_string(font, tip + Vector2(2, -2), axis[1], HORIZONTAL_ALIGNMENT_LEFT, -1, 12, axis[2])


func _draw_guides() -> void:
	for track in _fitted:
		var points := PackedVector2Array()
		for point in track:
			points.append(to_screen(point))
		draw_polyline(points, FITTED, 1.55, true)
	for track in _inferred:
		for index in range(1, track.size()):
			if index % 16 < 8:
				draw_line(to_screen(track[index - 1]), to_screen(track[index]), INFERRED, 1.45, true)
	draw_line(to_screen(_bar[0]), to_screen(_bar[1]), INK, 1.25, true)
	_draw_marker(to_screen(_far_maser), "Far-side maser", INFERRED)


func _draw_marker(pixel: Vector2, label: String, color: Color) -> void:
	if not Rect2(Vector2.ZERO, size).has_point(pixel):
		return
	draw_circle(pixel, 6.0, BACKGROUND, true, -1.0, true)
	draw_arc(pixel, 5.0, 0.0, TAU, 24, color, 1.5, true)
	draw_circle(pixel, 1.8, color, true, -1.0, true)
	var font := get_theme_default_font()
	var width := font.get_string_size(label, HORIZONTAL_ALIGNMENT_LEFT, -1, 13).x
	var label_x := pixel.x - width - 11.0 if label == "Galactic centre" else pixel.x + 11.0
	var text_x := clampf(label_x, 8.0, size.x - width - 8.0)
	var text_y := clampf(pixel.y - 9.0, 16.0, size.y - 8.0)
	draw_string_outline(font, Vector2(text_x, text_y), label, HORIZONTAL_ALIGNMENT_LEFT, -1, 13, 5, BACKGROUND)
	draw_string(font, Vector2(text_x, text_y), label, HORIZONTAL_ALIGNMENT_LEFT, -1, 13, color)


func _draw_scale(scale: float) -> void:
	var length_pc := 5000.0
	for length in [1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 250.0, 500.0, 1000.0, 2500.0, 5000.0]:
		if length * scale >= 55.0:
			length_pc = length
			break
	var start := Vector2(22, size.y - 24)
	var end := start + Vector2(length_pc * scale, 0)
	draw_line(start, end, INK, 1.0)
	for point in [start, end]:
		draw_line(point - Vector2(0, 4), point + Vector2(0, 4), INK, 1.0)
	var text := "%.1f kpc" % (length_pc / 1000.0) if length_pc >= 1000.0 else "%d pc" % length_pc
	draw_string(get_theme_default_font(), start - Vector2(0, 9), text, HORIZONTAL_ALIGNMENT_LEFT, -1, 13, MUTED)
