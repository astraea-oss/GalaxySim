extends SceneTree
## Milestone 6.0: the Rust extension loads in headless Godot and derives the same keys as Python.

const GOLDEN_HEX := "6b79f18426fbf15d03665ef18baa6098"  # histories.history_key(42, (510, 0, 1, 0, 131), b"instability")


func _initialize() -> void:
	var failures: PackedStringArray = []
	if not ClassDB.class_exists("FlightSession"):
		failures.append("the gx_gd extension did not register FlightSession")
	else:
		var session: Node = ClassDB.instantiate("FlightSession")
		if str(session.version()).is_empty():
			failures.append("FlightSession reports no version")
		var key: String = session.stream_key_hex(42, PackedInt64Array([510, 0, 1, 0, 131]), "instability")
		if key != GOLDEN_HEX:
			failures.append("key mismatch: %s" % key)
		session.free()
	for failure in failures:
		printerr(failure)
	print("Flight extension checks: %s" % ("passed" if failures.is_empty() else "failed"))
	quit(0 if failures.is_empty() else 1)
