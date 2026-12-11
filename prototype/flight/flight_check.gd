extends SceneTree
## Milestone 6.1 Godot gate: replay the CLI departure to the jump tick, match its state hash, take over
## and jump; then run the flight scene from a replay and steer it with real key input.

const RECORDING := "res://recordings/earth_departure.json"
const FlightScene = preload("res://flight.tscn")

var failures: PackedStringArray = []


func _initialize() -> void:
	call_deferred("_run")


func _check(condition: bool, description: String) -> void:
	if not condition:
		failures.append(description)


func _send(session: Node, request: Dictionary) -> Dictionary:
	return JSON.parse_string(session.command(JSON.stringify(request)))


func _key(code: Key) -> void:
	for pressed in [true, false]:
		var event := InputEventKey.new()
		event.keycode = code
		event.pressed = pressed
		root.push_input(event)


func _run() -> void:
	var recording: Dictionary = JSON.parse_string(FileAccess.get_file_as_string(RECORDING))
	var path := ProjectSettings.globalize_path(RECORDING)
	var session: Node = ClassDB.instantiate("FlightSession")
	var replay := _send(session, {"cmd": "replay", "path": path})
	_check(replay.get("ok", false) and replay["data"]["hash"] == recording["final_hash"],
			"replaying the CLI departure reproduces its state hash at the jump tick")
	_check(int(replay["tick"]) == int(recording["final_tick"]), "the replay stops at the recorded tick")
	var cockpit := _send(session, {"cmd": "cockpit"})
	_check(cockpit["data"]["jump"]["ready"] == true, "the jump drive is charged at the jump tick")
	var jump := _send(session, {"cmd": "jump"})
	_check(jump.get("ok", false) and jump["data"]["arrived"] == "Red dwarf", "taking over, the pilot jumps to the red dwarf")
	session.free()

	var flight: Control = FlightScene.instantiate()
	flight.startup = {"replay": RECORDING, "to_tick": "600"}
	root.size = Vector2i(1280, 800)
	root.add_child(flight)
	await process_frame
	await process_frame
	_check(int(flight.send({"cmd": "state_hash"})["tick"]) >= 600, "the flight scene starts from the replayed tick")
	var before := float(flight.cockpit["throttle"])
	flight.paused = true
	_key(KEY_S)
	await process_frame
	_check(float(flight.cockpit["throttle"]) < before, "the S key lowers the throttle through the simulation")
	_check(flight.session.bodies().size() == 4, "the scene draws the system's four bodies")
	flight.queue_free()
	await process_frame

	for failure in failures:
		printerr(failure)
	print("Flight checks: %s" % ("passed" if failures.is_empty() else "failed"))
	quit(0 if failures.is_empty() else 1)
