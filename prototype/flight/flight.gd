extends Control
## Minimal flight view (milestone 6.1): the Rust simulation drives everything through FlightSession.
## Top-down, log distance scale around the ship. Keys: W/S throttle, A/D turn, G grav/conventional,
## T next target, P point at target, J jump, C charge rate, 1–4 time warp, Space pause.
## Start options (user args after --): --scenario NAME --ship PRESET, --pack PATH --ship PRESET (from the
## galaxy map's "Fly here"), or --replay PATH [--to-tick N].

const INK := Color("#dae9ef")
const MUTED := Color("#8eafbf")
const ACCENT := Color("#7fe4bf")
const WARN := Color("#ffce86")
const BACKGROUND := Color("#08121b")
const KIND_COLORS := {"Star": Color("#ffe7a6"), "Planet": Color("#7fb8e0"), "Moon": Color("#c8c8c8")}
const WARPS := [1, 10, 100, 1000]
const RATES := [1.0, 0.5, 0.25, 0.0]

var session: Node
var startup: Dictionary = {}
var cockpit: Dictionary = {}
var last_events: Array = []
var warp_index := 0
var paused := false
var rate_index := 0
var target_index := -1
var message := ""


func _ready() -> void:
	session = ClassDB.instantiate("FlightSession")
	add_child(session)
	set_anchors_and_offsets_preset(Control.PRESET_FULL_RECT)
	focus_mode = Control.FOCUS_ALL
	if startup.is_empty():
		startup = _parse_args(OS.get_cmdline_user_args())
	var reply: Dictionary
	if startup.has("replay"):
		var request := {"cmd": "replay", "path": ProjectSettings.globalize_path(startup["replay"])}
		if startup.has("to_tick"):
			request["to_tick"] = int(startup["to_tick"])
		reply = send(request)
	elif startup.has("pack"):
		reply = send({"cmd": "load", "scenario": "orbit", "pack_path": str(startup["pack"]),
				"ship": startup.get("ship", "reference")})
	else:
		reply = send({"cmd": "load", "scenario": startup.get("scenario", "earth-departure"),
				"ship": startup.get("ship", "reference")})
	if not reply.get("ok", false):
		message = str(reply.get("error", {}).get("message", "Could not start the flight"))
	refresh()


static func _parse_args(args: PackedStringArray) -> Dictionary:
	var out := {}
	for index in range(0, args.size() - 1):
		if args[index].begins_with("--"):
			out[args[index].substr(2).replace("-", "_")] = args[index + 1]
	return out


func send(request: Dictionary) -> Dictionary:
	var reply: Variant = JSON.parse_string(session.command(JSON.stringify(request)))
	if not reply is Dictionary:
		return {"ok": false, "error": {"message": "unreadable reply"}}
	for event: Dictionary in reply.get("events", []):
		last_events.push_front(event)
	last_events = last_events.slice(0, 6)
	if not reply.get("ok", false) and request.get("cmd") != "replay":
		message = str(reply["error"]["message"])
	return reply


func refresh() -> void:
	var reply := send({"cmd": "cockpit"})
	if reply.get("ok", false):
		cockpit = reply["data"]
	queue_redraw()


func _process(_delta: float) -> void:
	if cockpit.is_empty() or paused:
		return
	send({"cmd": "advance", "ticks": WARPS[warp_index]})
	refresh()


func _unhandled_key_input(event: InputEvent) -> void:
	if not event is InputEventKey or not event.pressed or cockpit.is_empty():
		return
	message = ""
	match event.keycode:
		KEY_W, KEY_S:
			var throttle := clampf(float(cockpit["throttle"]) + (0.1 if event.keycode == KEY_W else -0.1), 0.0, 1.0)
			send({"cmd": "throttle", "value": snappedf(throttle, 0.01)})
		KEY_A, KEY_D:
			var heading: Array = cockpit["heading"]
			var angle := deg_to_rad(10.0 if event.keycode == KEY_A else -10.0)
			var h := Vector2(heading[0], heading[1]).rotated(angle)
			send({"cmd": "heading", "vector": [h.x, h.y, 0.0]})
		KEY_G:
			send({"cmd": "drive", "mode": "conventional" if cockpit["drive"] == "grav" else "grav"})
		KEY_T:
			_next_target()
		KEY_P:
			send({"cmd": "point_at"})
		KEY_J:
			send({"cmd": "jump"})
		KEY_C:
			rate_index = (rate_index + 1) % RATES.size()
			send({"cmd": "charge_rate", "value": RATES[rate_index]})
		KEY_1, KEY_2, KEY_3, KEY_4:
			warp_index = event.keycode - KEY_1
		KEY_SPACE:
			paused = not paused
	refresh()


func _next_target() -> void:
	var reply := send({"cmd": "targets"})
	if not reply.get("ok", false):
		return
	var names: Array = []
	for body: Dictionary in reply["data"]["bodies"]:
		names.append(body["name"])
	for system: Dictionary in reply["data"]["systems"]:
		names.append(system["name"])
	if names.is_empty():
		return
	target_index = (target_index + 1) % names.size()
	send({"cmd": "select", "target": names[target_index]})


func _radius(r: float) -> float:
	var outer := minf(size.x, size.y) * 0.5 - 30.0
	return outer * log(1.0 + r / 1.0e6) / log(1.0 + 1.0e13 / 1.0e6)


func _draw() -> void:
	draw_rect(Rect2(Vector2.ZERO, size), BACKGROUND)
	var font := get_theme_default_font()
	var centre := size * 0.5
	for exponent in [7, 8, 9, 10, 11, 12, 13]:
		var r := pow(10.0, exponent)
		draw_arc(centre, _radius(r), 0, TAU, 96, Color("#203847"), 1.0, true)
		var label := "%s km" % String.num(r / 1000.0, 0) if r < 1.0e10 else "%s au" % String.num(r / 1.496e11, 2)
		draw_string(font, centre + Vector2(_radius(r) + 3, -3), label, HORIZONTAL_ALIGNMENT_LEFT, -1, 10, MUTED)
	for body: Dictionary in session.bodies():
		var offset := Vector2(float(body["x"]), -float(body["y"]))
		var pixel := centre + offset.normalized() * _radius(offset.length())
		draw_circle(pixel, 5.0 if body["kind"] == "Star" else 3.5, KIND_COLORS.get(body["kind"], INK), true, -1.0, true)
		draw_string(font, pixel + Vector2(7, 4), str(body["name"]), HORIZONTAL_ALIGNMENT_LEFT, -1, 11, INK)
	if not cockpit.is_empty():
		var heading: Array = cockpit["heading"]
		var tip := centre + Vector2(heading[0], -heading[1]) * 18.0
		draw_line(centre, tip, ACCENT, 2.0, true)
		draw_circle(centre, 4.0, ACCENT, true, -1.0, true)
	var lines := _cockpit_lines()
	var y := 24.0
	for line: String in lines:
		draw_string(font, Vector2(16, y), line, HORIZONTAL_ALIGNMENT_LEFT, -1, 13, INK)
		y += 18.0
	y += 8.0
	if not message.is_empty():
		draw_string(font, Vector2(16, y), message, HORIZONTAL_ALIGNMENT_LEFT, size.x - 32, 13, WARN)
		y += 20.0
	for event: Dictionary in last_events:
		draw_string(font, Vector2(16, y), str(event["message"]), HORIZONTAL_ALIGNMENT_LEFT, size.x - 32, 12, MUTED)
		y += 16.0
	draw_string(font, Vector2(16, size.y - 14), "W/S throttle · A/D turn · G drive · T target · P point at · J jump · C charge rate · 1–4 warp · Space pause",
			HORIZONTAL_ALIGNMENT_LEFT, -1, 11, MUTED)


func _cockpit_lines() -> Array:
	if cockpit.is_empty():
		return ["No flight loaded"]
	var jump: Dictionary = cockpit["jump"]
	var power: Dictionary = cockpit["power"]
	var lines := ["%s · near %s (%s)" % [cockpit["system"], cockpit["near"], _distance(float(cockpit["distance_to_near_m"]))],
			"Speed %s · %s drive, throttle %d%% · grav cap %s" % [_speed(float(cockpit["speed_m_s"])), cockpit["drive"],
					roundi(100 * float(cockpit["throttle"])), _speed(float(cockpit["grav_cap_m_s"]))],
			"Jump: %s · charge %.0f / %.0f MJ · range %.0f ly · rate %d%%" % [
					"blocked" if jump["blocked"] else "READY" if jump["ready"] else "charging" if cockpit.has("target") else "no destination",
					jump["stored_mj"], jump["capacity_mj"], jump["range_ly"], roundi(100 * float(jump["charge_rate"]))],
			"Power: jump %.0f of %.0f MW%s" % [power["jump_draw_mw"], power["reactor_mw"],
					" · OTHER SYSTEMS OFFLINE" if power["systems_offline"] else ""],
			"Time warp %d× %s" % [WARPS[warp_index], "(paused)" if paused else ""]]
	if jump["block_reason"] != null:
		lines.append(str(jump["block_reason"]))
	if cockpit.has("target"):
		var target: Dictionary = cockpit["target"]
		if target["kind"] == "system":
			var eta: Variant = target["spool_eta_s"]
			lines.append("Target %s · %.2f ly · %s" % [target["name"], target["distance_ly"],
					"charged in %.0f s" % eta if eta != null else "out of range" if not target["in_range"] else "cannot charge here"])
		else:
			lines.append("Target %s · %s · closing %s" % [target["name"], _distance(float(target["distance_m"])),
					_speed(float(target["closing_speed_m_s"]))])
	return lines


static func _distance(m: float) -> String:
	if m >= 1.496e9:
		return "%.3f au" % (m / 1.496e11)
	return "%s km" % String.num(m / 1000.0, 0)


static func _speed(v: float) -> String:
	if v >= 2.998e7:
		return "%.2f c" % (v / 2.998e8)
	if v >= 1000.0:
		return "%.1f km/s" % (v / 1000.0)
	return "%.0f m/s" % v
