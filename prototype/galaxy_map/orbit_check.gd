extends SceneTree

const GalaxyMap = preload("res://galaxy_map.tscn")
const GalaxySpace = preload("res://galaxy_space.gd")

var failures: PackedStringArray = []


func _initialize() -> void:
	call_deferred("_run")


func _check(condition: bool, description: String) -> void:
	if not condition:
		failures.append(description)


func _drag_chart(chart: Control, button: MouseButton, delta: Vector2) -> void:
	var cursor := chart.get_global_rect().get_center()
	var mask := MOUSE_BUTTON_MASK_RIGHT if button == MOUSE_BUTTON_RIGHT else MOUSE_BUTTON_MASK_MIDDLE
	var press := InputEventMouseButton.new()
	press.position = cursor
	press.button_index = button
	press.button_mask = mask
	press.pressed = true
	root.push_input(press, true)
	var motion := InputEventMouseMotion.new()
	motion.position = cursor + delta
	motion.relative = delta
	motion.button_mask = mask
	root.push_input(motion, true)
	var release := InputEventMouseButton.new()
	release.position = motion.position
	release.button_index = button
	root.push_input(release, true)


func _hold_key(key: Key) -> void:
	for pressed in [true, false]:
		var event := InputEventKey.new()
		event.keycode = key
		event.physical_keycode = key
		event.pressed = pressed
		root.push_input(event, true)
		if pressed:
			await create_timer(0.12).timeout


func _run() -> void:
	root.size = Vector2i(1280, 800)
	var map := GalaxyMap.instantiate()
	root.add_child(map)
	for attempt in range(150):
		if not map.catalog.catalogue.is_empty():
			break
		await create_timer(0.10).timeout
	if map.catalog.catalogue.is_empty():
		printerr("The local catalogue did not load for the orbit check.")
		quit(1)
		return

	var chart: Control = map.chart
	var centre: Vector2 = chart.camera_pc
	var height: float = chart.camera_height_pc
	chart.set_view_angles(0.0, 0.0)
	_check(chart.to_screen(centre, height - 4).distance_to(chart.to_screen(centre, height + 4)) < 0.001,
			"face-on mode projects equal X/Y positions together")
	chart.set_view_angles(0.0, 90.0)
	var below: Vector2 = chart.to_screen(centre, height - 4)
	var above: Vector2 = chart.to_screen(centre, height + 4)
	_check(is_equal_approx(below.x, above.x) and below.y > above.y,
			"edge-on mode displays actual height as vertical separation")
	_check(is_equal_approx(below.y - above.y, chart._scale() * 8.0),
			"the edge-on projection uses the map's real parsec scale")

	var star: Dictionary = chart._visible_stars[0]
	var pc: Array = star["pc"]
	chart.set_view_angles(28.0, 45.0)
	var plotted: Vector2 = chart.to_screen(Vector2(pc[0], pc[1]), float(pc[2]))
	var rendered: Vector2 = chart._space.camera.unproject_position(GalaxySpace.world_point(Vector2(pc[0], pc[1]), float(pc[2])))
	_check(plotted.distance_to(rendered) < 1.0, "selection markers align with the rendered 3D camera")
	chart.select_catalogue_object(star)
	chart.set_destination()
	var start_distance: float = chart.distance_to_destination()
	var start_yaw: float = chart.orbit_yaw
	var start_tilt: float = chart.orbit_tilt
	var foreground: Vector3 = GalaxySpace.world_point(centre, height) + chart._space.camera.transform.basis.z * 4.0
	var foreground_pc := Vector2(foreground.x, -foreground.z)
	var foreground_x: float = chart.to_screen(foreground_pc, foreground.y).x
	var cursor: Vector2 = chart.get_global_rect().get_center()
	var right := InputEventMouseButton.new()
	right.position = cursor
	right.button_index = MOUSE_BUTTON_RIGHT
	right.button_mask = MOUSE_BUTTON_MASK_RIGHT
	right.pressed = true
	root.push_input(right, true)
	var motion := InputEventMouseMotion.new()
	motion.position = cursor + Vector2(90, -65)
	motion.relative = Vector2(90, -65)
	motion.button_mask = MOUSE_BUTTON_MASK_RIGHT
	root.push_input(motion, true)
	var right_x: float = chart.to_screen(foreground_pc, foreground.y).x
	_check(right_x > foreground_x and chart.orbit_tilt != start_tilt,
			"rightward orbit drag moves the near side right and still tilts")
	motion = InputEventMouseMotion.new()
	motion.position = cursor
	motion.relative = Vector2(-90, 0)
	motion.button_mask = MOUSE_BUTTON_MASK_RIGHT
	root.push_input(motion, true)
	_check(chart.to_screen(foreground_pc, foreground.y).x < right_x and is_equal_approx(chart.orbit_yaw, start_yaw),
			"leftward orbit drag moves the near side left")
	right = InputEventMouseButton.new()
	right.position = motion.position
	right.button_index = MOUSE_BUTTON_RIGHT
	root.push_input(right, true)
	_check(chart.selected_object["id"] == star["id"] and is_equal_approx(chart.distance_to_destination(), start_distance),
			"orbiting preserves the star selection and route distance")

	chart.set_view_angles(0.0, 0.0)
	chart.grab_focus()
	var old_focus: Vector2 = chart.camera_pc
	await _hold_key(KEY_D)
	await _hold_key(KEY_W)
	_check(chart.camera_pc.x > old_focus.x and chart.camera_pc.y > old_focus.y, "WASD moves the focus laterally")
	var old_height: float = chart.camera_height_pc
	await _hold_key(KEY_E)
	var raised_height: float = chart.camera_height_pc
	await _hold_key(KEY_Q)
	_check(raised_height > old_height and chart.camera_height_pc < raised_height, "E raises and Q lowers the focus")
	_check(Vector2(chart.to_screen(chart.camera_pc, chart.camera_height_pc)).distance_to(chart.size * 0.5) < 0.001,
			"the projected grid centre stays on the moved focus")

	var first := {"id": "start", "kind": "Compact cluster", "pc": [8178, 0, 20],
			"target_mass": 700, "age_gyr": 0.01, "radius_pc": 3}
	var next := {"id": "next", "kind": "Association", "pc": [8181, 4, 32],
			"target_mass": 800, "age_gyr": 0.02, "radius_pc": 7}
	chart.select_catalogue_object(first)
	chart.use_selection_as_start()
	_check(chart.camera_pc.is_equal_approx(Vector2(8178, 0)) and chart.camera_height_pc == 20,
			"using a selected object as the start centres the grid on its 3D position")
	chart.select_catalogue_object(next)
	chart.set_destination()
	var leg: Vector3 = chart.leg_distances(chart.destination_pc, chart.destination_height)
	_check(leg.is_equal_approx(Vector3(5, 12, 13)), "the selected next stop reports lateral, signed vertical, and direct distance")
	_check("5.00 pc lateral" in map.route_label.text and "+12.00 pc vertical" in map.route_label.text,
			"the Navigate panel shows both components")

	var near_edge := rad_to_deg(acos(0.16))
	var corner := Vector2(8181, 4)
	var ring_centre: Vector3 = chart._range_centre()
	chart.set_view_angles(28.0, near_edge - 0.05)
	var before_edge: Vector2 = chart._range_ring(ring_centre, 5.0)[18]
	chart.set_view_angles(28.0, near_edge + 0.05)
	var after_edge: Vector2 = chart._range_ring(ring_centre, 5.0)[18]
	_check(before_edge.distance_to(after_edge) < 1.0, "range rings project continuously through the former flip angle")
	chart.set_view_angles(28.0, 90.0)
	var edge_ring: PackedVector2Array = chart._range_ring(ring_centre, 5.0)
	_check(is_equal_approx(edge_ring[18].y, chart.size.y * 0.5), "the range ring collapses to a line edge-on")
	for offset: Vector3 in [Vector3(3, 12, -4), Vector3(3, -12, -4), Vector3(0, 6, 0)]:
		var arc: PackedVector3Array = chart._range_arc_offsets(offset)
		_check(is_zero_approx(arc[0].y) and arc[-1].is_equal_approx(offset),
				"the arc starts on the range ring and lands on the object")
		for sample in arc:
			_check(is_equal_approx(sample.length(), offset.length()), "every point on the arc has the true 3D radius")
	_check(chart._range_arc_offsets(Vector3(3, 0, -4)).is_empty(), "an object in the plane sits on the ring itself")
	chart.focus_at(chart.camera_pc, chart.zoom, 35.0)
	_check(chart._range_centre().is_equal_approx(ring_centre), "the rings stay centred on the pinned journey start")
	_check(chart.leg_distances(corner, 32.0).is_equal_approx(Vector3(5, 12, 13)),
			"raising the grid leaves the journey measurements tied to its start")
	_check(chart.measured_distances(corner, 32.0).is_equal_approx(Vector3(5, 12, 13)),
			"a pinned ruler uses the selected start even after the camera moves")
	map.measurement_picker.select(0)
	map.measurement_picker.item_selected.emit(0)
	_check(chart._range_centre().is_equal_approx(GalaxySpace.world_point(chart.camera_pc, 35.0)),
			"grid-centred rings follow the moving focus height")
	_check(chart.measured_distances(corner, 32.0).is_equal_approx(Vector3(5, -3, sqrt(34.0))),
			"switching the ruler to the grid centre changes all measurements together")
	_check("Grid centre to selection" in map.selection_label.text and "5.83 pc direct" in map.selection_label.text,
			"the selection readout identifies the reference and direct distance")

	chart.set_view_angles(28.0, -40.0)
	_check(is_zero_approx(chart.orbit_tilt) and chart._space.camera.transform.basis.z.is_equal_approx(Vector3.UP),
			"the first limit looks down from the north pole of the viewing sphere")
	chart.set_view_angles(28.0, 220.0)
	_check(is_equal_approx(chart.orbit_tilt, 180.0) and chart._space.camera.transform.basis.z.is_equal_approx(Vector3.DOWN),
			"the opposite limit looks up from the south pole of the viewing sphere")
	chart.set_view_angles(28.0, 70.0)
	_drag_chart(chart, MOUSE_BUTTON_RIGHT, Vector2(0, -125))
	_check(is_equal_approx(chart.orbit_tilt, 110.0) and chart._space.camera.transform.basis.z.y < 0.0,
			"a single drag crosses edge-on from above the map to below it")
	for tilt: float in [45.0, 90.0, 135.0]:
		chart.set_view_angles(28.0, tilt)
		var focus: Vector2 = chart.camera_pc
		var elevation: float = chart.camera_height_pc
		var near_point: Vector3 = GalaxySpace.world_point(focus, elevation) + chart._space.camera.transform.basis.z * 4.0
		var near_pc := Vector2(near_point.x, -near_point.z)
		var near_x: float = chart.to_screen(near_pc, near_point.y).x
		_drag_chart(chart, MOUSE_BUTTON_RIGHT, Vector2(30, 0))
		_check(chart.to_screen(near_pc, near_point.y).x > near_x, "the near side follows a rightward orbit at %s degrees" % tilt)
		var projected: Vector2 = chart.to_screen(focus, elevation)
		_drag_chart(chart, MOUSE_BUTTON_MIDDLE, Vector2(30, 0))
		_check(chart.to_screen(focus, elevation).distance_to(projected + Vector2(30, 0)) < 0.1,
				"horizontal pan follows the mouse at %s degrees" % tilt)
	chart.set_view_angles(179.95, 45.0)
	var wrapped_before: Vector2 = chart.to_screen(corner, 32.0)
	chart.set_view_angles(180.05, 45.0)
	var wrapped_after: Vector2 = chart.to_screen(corner, 32.0)
	_check(wrapped_before.distance_to(wrapped_after) < 1.0, "horizontal orbit stays continuous across 180 degrees")

	map._fit_galaxy()
	chart.set_view_angles(0.0, 90.0)
	var cloud: MultiMesh = chart._space._layers["cloud"]["node"].multimesh
	_check(cloud.instance_count > 15000, "the overview has a spatial point cloud")
	var overview: Dictionary = JSON.parse_string(FileAccess.get_file_as_string("res://galaxy_navigation.json"))
	var above_disc := false
	var below_disc := false
	for point: Array in overview["cloud_pc"]:
		var world_height := float(point[2])
		above_disc = above_disc or world_height > 1000
		below_disc = below_disc or world_height < -1000
		if above_disc and below_disc:
			break
	_check(above_disc and below_disc, "the overview includes points on both sides of the disc")

	map.tabs.current_tab = 1
	map.coord_x.text = "8.178"
	map.coord_y.text = "0"
	map.coord_z.text = "0.125"
	map.coord_z.text_submitted.emit(map.coord_z.text)
	for attempt in range(150):
		if not map.catalog.catalogue.is_empty() and float(map.catalog.catalogue["centre_pc"][2]) == 125.0:
			break
		await create_timer(0.10).timeout
	_check(not map.catalog.catalogue.is_empty() and float(map.catalog.catalogue["centre_pc"][2]) == 125.0,
			"an explicit Z coordinate opens a region above the galactic plane")

	for failure in failures:
		printerr(failure)
	print("Galaxy orbit checks: %s" % ("passed" if failures.is_empty() else "failed"))
	quit(0 if failures.is_empty() else 1)
