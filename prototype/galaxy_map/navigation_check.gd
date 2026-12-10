extends SceneTree

const GalaxyMap = preload("res://galaxy_map.tscn")

var failures: PackedStringArray = []


func _initialize() -> void:
	call_deferred("_run")


func _check(condition: bool, description: String) -> void:
	if not condition:
		failures.append(description)


func _mouse_button(pixel: Vector2, index: MouseButton, pressed: bool, hold_ctrl: bool = false) -> void:
	var event := InputEventMouseButton.new()
	event.position = pixel
	event.button_index = index
	event.pressed = pressed
	event.ctrl_pressed = hold_ctrl
	if pressed and index == MOUSE_BUTTON_LEFT:
		event.button_mask = MOUSE_BUTTON_MASK_LEFT
	elif pressed and index == MOUSE_BUTTON_RIGHT:
		event.button_mask = MOUSE_BUTTON_MASK_RIGHT
	root.push_input(event, true)


func _run() -> void:
	root.size = Vector2i(1280, 800)
	var map := GalaxyMap.instantiate()
	map.set_meta("start_at_sol", false)
	root.add_child(map)
	await process_frame
	await process_frame
	map.tabs.current_tab = 1
	var chart: Control = map.chart
	chart.set_view_angles(0.0, 0.0)
	chart.set_filters("Stars", "")
	await process_frame
	await process_frame
	var origin: Vector2 = chart.origin_pc
	_check(origin.is_equal_approx(Vector2(8178, 0)), "loads the model's solar origin")
	_check(chart.size.x > 500 and chart.size.y > 500, "the chart fills the available viewport")
	_check(chart.selected == null and map.destination_button.disabled, "there is no destination before selection")

	var desired := Vector2(-12090, 2652)
	var pixel: Vector2 = chart.get_global_transform() * chart.to_screen(desired)
	var planar_round_trip: Vector2 = chart.from_screen(chart.get_global_transform().affine_inverse() * pixel)
	_check(planar_round_trip.distance_to(desired) < 0.1, "chart projection round-trips")
	_mouse_button(pixel, MOUSE_BUTTON_LEFT, true)
	_mouse_button(pixel, MOUSE_BUTTON_LEFT, false)
	_check(chart.selected == Vector2i(-49, 10), "click selects the far-side sector with floor indexing")
	_check(not map.destination_button.disabled, "selection enables the destination button")
	var button_pixel: Vector2 = map.destination_button.get_global_rect().get_center()
	_mouse_button(button_pixel, MOUSE_BUTTON_LEFT, true)
	_mouse_button(button_pixel, MOUSE_BUTTON_LEFT, false)
	_check(chart.destination == Vector2i(-49, 10), "destination has the selected sector's address")
	_check(is_equal_approx(chart.distance_to_destination(), origin.distance_to(Vector2(-12125, 2625))),
			"plotted distance is from the origin to the selected sector centre")

	var old_zoom: float = chart.zoom
	_mouse_button(pixel, MOUSE_BUTTON_WHEEL_UP, true, true)
	_mouse_button(pixel, MOUSE_BUTTON_WHEEL_UP, false, true)
	_check(chart.zoom > old_zoom, "mouse wheel zooms")
	var mouse_world: Vector2 = chart.from_screen(chart.get_global_transform().affine_inverse() * pixel)
	_check(mouse_world.distance_to(desired) < 0.1, "Ctrl-wheel zoom keeps the cursor's world point fixed")
	var fixed_focus: Vector2 = chart.camera_pc
	_mouse_button(pixel, MOUSE_BUTTON_WHEEL_UP, true)
	_mouse_button(pixel, MOUSE_BUTTON_WHEEL_UP, false)
	_check(chart.camera_pc.is_equal_approx(fixed_focus), "normal wheel zoom keeps the grid focus fixed")
	_mouse_button(pixel, MOUSE_BUTTON_MIDDLE, true)
	var previous: Vector2 = chart.camera_pc
	var point_before: Vector2 = chart.to_screen(desired)
	var drag := InputEventMouseMotion.new()
	drag.position = pixel + Vector2(35, 12)
	drag.relative = Vector2(35, 12)
	drag.button_mask = MOUSE_BUTTON_MASK_MIDDLE
	root.push_input(drag, true)
	_mouse_button(drag.position, MOUSE_BUTTON_MIDDLE, false)
	_check(chart.camera_pc.x < previous.x and chart.camera_pc.y > previous.y, "middle drag pans the chart")
	_check(chart.to_screen(desired).distance_to(point_before + drag.relative) < 0.1,
			"middle drag moves map content in the direction of the mouse")
	_check(chart.destination == Vector2i(-49, 10), "pan and zoom preserve the destination")

	map.coord_x.text = "0.5"
	map.coord_y.text = "-1.1"
	map.coord_y.text_submitted.emit(map.coord_y.text)
	_check(chart.selected == Vector2i(2, -5), "coordinate lookup selects and focuses the right sector")
	_check(chart.destination == Vector2i(-49, 10), "coordinate lookup preserves the existing route")
	map.coord_x.text = "300"
	map.coord_x.text_submitted.emit(map.coord_x.text)
	_check(not map.coord_error.text.is_empty() and chart.selected == Vector2i(2, -5),
			"out-of-bounds coordinates show an error and leave the selection intact")
	map.tabs.current_tab = 1
	await process_frame
	await process_frame
	var clear_pixel: Vector2 = map.clear_button.get_global_rect().get_center()
	var move := InputEventMouseMotion.new()
	move.position = clear_pixel
	root.push_input(move, true)
	_mouse_button(clear_pixel, MOUSE_BUTTON_LEFT, true)
	_mouse_button(clear_pixel, MOUSE_BUTTON_LEFT, false)
	_check(chart.destination == null and map.clear_button.disabled, "clear removes the route")

	for failure in failures:
		printerr(failure)
	print("Galaxy navigation checks: %s" % ("passed" if failures.is_empty() else "failed"))
	quit(0 if failures.is_empty() else 1)
