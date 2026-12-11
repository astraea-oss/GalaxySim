extends Control
## Top-down view of one generated system on a logarithmic distance scale.
## Orbit orientation and phase come from the record's display stream and are visual only.

signal back_requested
signal body_selected(body: Dictionary)
signal frame_changed(host_index: int)
signal fly_requested(ship: String)

const NumberFormat = preload("res://number_format.gd")
const BACKGROUND := Color("#08121b")
const RING := Color("#203847")
const INK := Color("#dae9ef")
const MUTED := Color("#8eafbf")
const SELECTED := Color("#ffce86")
const HZ_CONSERVATIVE := Color(0.32, 0.78, 0.45, 0.22)
const HZ_OPTIMISTIC := Color(0.32, 0.78, 0.45, 0.09)
const SNOW := Color("#9fd3e6")
const STAR_COLORS := {"O": Color("#85bcff"), "B": Color("#a4d9ff"), "A": Color("#d3ecff"),
		"F": Color("#e8f5ff"), "G": Color("#ffe7a6"), "K": Color("#ffc486"), "M": Color("#f78b79"),
		"L": Color("#ce83a3"), "Brown dwarf": Color("#c290bd"), "White dwarf": Color("#e3faff"),
		"Evolved": Color("#ffb36b"), "Pre-main sequence": Color("#ffd9a0"),
		"Black hole": Color("#b49cf2"), "Neutron star": Color("#a4a6ff")}
const WORLD_COLORS := [["hot Jupiter", Color("#ff9a5c")], ["gas giant", Color("#e0b483")],
		["sub-Saturn", Color("#d9c08e")], ["ice giant", Color("#7fb8e0")], ["gas dwarf", Color("#a9c6d9")],
		["lava world", Color("#ff6a3d")], ["ocean world", Color("#4d9de0")], ["water world", Color("#5aa9d6")],
		["frozen water world", Color("#cfe6f2")], ["temperate world", Color("#6fd08c")],
		["frozen world", Color("#d7e3ea")], ["hothouse world", Color("#f2c94c")], ["desert world", Color("#d8a464")],
		["hot airless rock", Color("#c77d5a")], ["airless rock", Color("#9a9a9a")]]
const BELT_COLORS := {"rocky": Color("#c2a77f"), "mixed": Color("#b4b7a8"), "icy": Color("#9fd3e6")}
const SPEEDS := [0.0, 1.0, 365.25, 36525.0]
const SPEED_LABELS := ["Paused", "1 day per second", "1 year per second", "100 years per second"]
const DYNAMIC_RANGE := 10000.0
const DAYS_PER_YEAR := 365.25

var record: Dictionary = {}
var host_index := 0
var time_days := 0.0
var speed := 1.0
var r_max := 10.0
var selected_key := ""
var status_text := ""
var host_picker: OptionButton
var speed_picker: OptionButton
var back_button: Button
var ship_picker: OptionButton
var fly_button: Button
var _hover_key := ""
var _bodies: Array[Dictionary] = []


func _ready() -> void:
	clip_contents = true
	focus_mode = Control.FOCUS_ALL
	mouse_filter = Control.MOUSE_FILTER_STOP
	var bar := HBoxContainer.new()
	bar.add_theme_constant_override("separation", 8)
	bar.position = Vector2(12, 12)
	add_child(bar)
	back_button = Button.new()
	back_button.text = "Back to galaxy"
	back_button.pressed.connect(func() -> void: back_requested.emit())
	bar.add_child(back_button)
	host_picker = OptionButton.new()
	host_picker.tooltip_text = "Orbit centre: planets and belts of this star or pair are drawn."
	host_picker.item_selected.connect(func(index: int) -> void: set_host(index))
	bar.add_child(host_picker)
	speed_picker = OptionButton.new()
	for label: String in SPEED_LABELS:
		speed_picker.add_item(label)
	speed_picker.select(1)
	speed_picker.item_selected.connect(func(index: int) -> void: speed = SPEEDS[index])
	bar.add_child(speed_picker)
	var fit := Button.new()
	fit.text = "Fit"
	fit.pressed.connect(fit_view)
	bar.add_child(fit)
	ship_picker = OptionButton.new()
	for ship in ["scout", "reference", "capital"]:
		ship_picker.add_item(ship.capitalize() + " ship")
	ship_picker.select(1)
	ship_picker.tooltip_text = "Scout 10 t, reference 1,000 t, capital 1,000,000 t"
	bar.add_child(ship_picker)
	fly_button = Button.new()
	fly_button.text = "Fly here"
	fly_button.tooltip_text = "Open this system in the flight simulator, in orbit around its first planet."
	fly_button.pressed.connect(func() -> void:
		fly_requested.emit(["scout", "reference", "capital"][ship_picker.selected])
	)
	bar.add_child(fly_button)


func show_loading(text: String) -> void:
	record = {}
	_bodies.clear()
	status_text = text
	host_picker.clear()
	host_picker.disabled = true
	fly_button.disabled = true
	queue_redraw()


static func _ints(values: Array) -> Array:
	var result: Array = []
	for value in values:
		result.append(int(value))
	return result


static func normalise(data: Dictionary) -> Dictionary:
	## JSON numbers arrive as floats; component lists are compared and matched as integers.
	for host: Dictionary in data["hosts"]:
		host["components"] = _ints(host["components"])
	for row: Dictionary in data["planets"] + data["belts"]:
		row["host"] = _ints(row["host"])
	for star: Dictionary in data["stars"]:
		star["component"] = int(star["component"])
		if star["orbit"] is Dictionary:
			star["orbit"]["host"] = _ints(star["orbit"]["host"])
	return data


func set_record(data: Dictionary, component: int = 0) -> void:
	record = normalise(data)
	status_text = ""
	time_days = 0.0
	selected_key = ""
	host_picker.clear()
	host_picker.disabled = false
	fly_button.disabled = false
	var hosts: Array = record["hosts"]
	var chosen := 0
	var best := -1
	for index in hosts.size():
		var host: Dictionary = hosts[index]
		host_picker.add_item("%s · %s" % [host["label"], _counts(int(host["planets"]), int(host["belts"]))])
		var components: Array = host["components"]
		# Open on the selected star's own host, unless it is empty and another host has bodies.
		var score := int(components.size() == 1 and int(components[0]) == component) * 2 \
				+ int(int(host["planets"]) + int(host["belts"]) > 0) * 3
		if score > best:
			best = score
			chosen = index
	set_host(chosen)
	set_process(true)


func set_host(index: int) -> void:
	if record.is_empty():
		return
	host_index = clampi(index, 0, record["hosts"].size() - 1)
	if host_picker.selected != host_index:
		host_picker.select(host_index)
	fit_view()
	frame_changed.emit(host_index)


func current_host() -> Dictionary:
	return {} if record.is_empty() else record["hosts"][host_index]


func host_planets() -> Array:
	var host := current_host()
	var result: Array = []
	if host.is_empty():
		return result
	for planet: Dictionary in record["planets"]:
		if planet["host"] == host["components"]:
			result.append(planet)
	return result


func host_belts() -> Array:
	var host := current_host()
	var result: Array = []
	if host.is_empty():
		return result
	for belt: Dictionary in record["belts"]:
		if belt["host"] == host["components"]:
			result.append(belt)
	return result


static func _counts(planets: int, belts: int) -> String:
	var parts: PackedStringArray = []
	parts.append("%d planet%s" % [planets, "" if planets == 1 else "s"])
	if belts > 0:
		parts.append("%d belt%s" % [belts, "" if belts == 1 else "s"])
	return ", ".join(parts)


# --- Orbits -----------------------------------------------------------------------------------

static func kepler_position(semimajor: float, eccentricity: float, period_days: float, periapse_deg: float,
		anomaly_deg: float, t_days: float) -> Vector2:
	var mean := deg_to_rad(anomaly_deg) + (TAU * t_days / period_days if period_days > 0 else 0.0)
	mean = fposmod(mean, TAU)
	var e := clampf(eccentricity, 0.0, 0.999)
	var big_e := mean if e < 0.8 else PI
	for i in 30:
		var step := (big_e - e * sin(big_e) - mean) / (1.0 - e * cos(big_e))
		big_e -= step
		if absf(step) < 1e-12:
			break
	return _orbit_point(semimajor, e, periapse_deg, big_e)


static func _orbit_point(semimajor: float, e: float, periapse_deg: float, big_e: float) -> Vector2:
	var local := Vector2(semimajor * (cos(big_e) - e), semimajor * sqrt(maxf(0.0, 1.0 - e * e)) * sin(big_e))
	return local.rotated(deg_to_rad(periapse_deg))


func _orbit_now(orbit: Dictionary) -> Vector2:
	var display: Dictionary = orbit["display"]
	return kepler_position(float(orbit["semimajor_au"]), float(orbit["eccentricity"]), float(orbit["period_days"]),
			float(display["periapse_deg"]), float(display["mean_anomaly_deg"]), time_days)


func _star_mass(component: int) -> float:
	return float(record["stars"][component]["birth_mass"])


func star_positions() -> Array[Vector2]:
	## Positions in AU relative to the inner pair's barycentre (or the single star).
	var stars: Array = record["stars"]
	var positions: Array[Vector2] = [Vector2.ZERO]
	if stars.size() >= 2:
		var relative := _orbit_now(stars[1]["orbit"])
		var m_a := _star_mass(0)
		var m_b := _star_mass(1)
		positions = [-relative * m_b / (m_a + m_b), relative * m_a / (m_a + m_b)]
	if stars.size() == 3:
		positions.append(_orbit_now(stars[2]["orbit"]))
	return positions


func frame_centre(positions: Array[Vector2]) -> Vector2:
	var components: Array = current_host()["components"]
	if components.size() == 1:
		return positions[int(components[0])]
	if components.size() == 2:
		return Vector2.ZERO
	var m_ab := _star_mass(0) + _star_mass(1)
	var m_c := _star_mass(2)
	return positions[2] * m_c / (m_ab + m_c)


func star_tracks() -> Array[Dictionary]:
	## Stellar tracks for the chosen centre: [{orbit, scale, origin, label}] (origin is the track centre in AU).
	var stars: Array = record["stars"]
	var tracks: Array[Dictionary] = []
	if stars.size() < 2:
		return tracks
	var components: Array = current_host()["components"]
	var inner: Dictionary = stars[1]["orbit"]
	var m_a := _star_mass(0)
	var m_b := _star_mass(1)
	var outer: Dictionary = stars[2]["orbit"] if stars.size() == 3 else {}
	var m_c := _star_mass(2) if stars.size() == 3 else 0.0
	match components:
		[0]:
			tracks.append({"orbit": inner, "scale": 1.0, "label": "B", "exact": true})
			if not outer.is_empty():
				tracks.append({"orbit": outer, "scale": 1.0, "label": "C (approximate)", "exact": false})
		[1]:
			tracks.append({"orbit": inner, "scale": -1.0, "label": "A", "exact": true})
			if not outer.is_empty():
				tracks.append({"orbit": outer, "scale": 1.0, "label": "C (approximate)", "exact": false})
		[0, 1]:
			tracks.append({"orbit": inner, "scale": -m_b / (m_a + m_b), "label": "A", "exact": true})
			tracks.append({"orbit": inner, "scale": m_a / (m_a + m_b), "label": "B", "exact": true})
			if not outer.is_empty():
				tracks.append({"orbit": outer, "scale": 1.0, "label": "C", "exact": true})
		[2]:
			tracks.append({"orbit": outer, "scale": -1.0, "label": "centre of A and B", "exact": true})
		[0, 1, 2]:
			tracks.append({"orbit": outer, "scale": -m_c / (m_a + m_b + m_c), "label": "centre of A and B", "exact": true})
			tracks.append({"orbit": outer, "scale": (m_a + m_b) / (m_a + m_b + m_c), "label": "C", "exact": true})
	return tracks


# --- Scale ------------------------------------------------------------------------------------

func r0() -> float:
	return r_max / DYNAMIC_RANGE


func _k() -> float:
	return (minf(size.x, size.y) * 0.5 - 26.0) / log(1.0 + DYNAMIC_RANGE)


func screen_radius(r_au: float) -> float:
	return _k() * log(1.0 + maxf(r_au, 0.0) / r0())


func to_screen(au: Vector2) -> Vector2:
	var r := au.length()
	var centre := size * 0.5 + Vector2(0, 16)
	if r <= 0.0:
		return centre
	return centre + au / r * screen_radius(r)


func edge_radius() -> float:
	return minf(size.x, size.y) * 0.5 - 12.0


func body_pixel(body: Dictionary) -> Vector2:
	## Screen position; stars beyond the view are pinned to its edge in their true direction.
	var au: Vector2 = body["au"]
	if body["kind"] == "star" and screen_radius(au.length()) > edge_radius():
		return to_screen(Vector2.ZERO) + au.normalized() * edge_radius()
	return to_screen(au)


func fit_view() -> void:
	if record.is_empty():
		return
	var extent := 0.05
	for planet: Dictionary in host_planets():
		extent = maxf(extent, float(planet["semimajor_au"]) * (1.0 + float(planet["eccentricity"])))
	for belt: Dictionary in host_belts():
		extent = maxf(extent, float(belt["outer_au"]))
	var zone: Variant = current_host().get("habitable_zone_au")
	if zone is Dictionary:
		extent = maxf(extent, float(zone["optimistic_outer"]))
	if host_planets().is_empty() and host_belts().is_empty():
		# Nothing orbits this centre: fit the stars instead.
		for track in star_tracks():
			var orbit: Dictionary = track["orbit"]
			extent = maxf(extent, absf(float(track["scale"])) * float(orbit["semimajor_au"]) * (1.0 + float(orbit["eccentricity"])))
	r_max = clampf(extent * 1.15, 0.02, 200000.0)
	queue_redraw()


func zoom_by(factor: float) -> void:
	r_max = clampf(r_max / factor, 0.002, 200000.0)
	queue_redraw()


# --- Bodies ------------------------------------------------------------------------------------

static func world_color(description: String) -> Color:
	for row: Array in WORLD_COLORS:
		if description == row[0]:
			return row[1]
	for row: Array in WORLD_COLORS:
		if description.contains(row[0]):
			return row[1]
	return Color("#bbbbbb")


static func planet_pixels(radius_earth: float) -> float:
	return clampf(3.5 + 3.0 * log(maxf(radius_earth, 0.1)) / log(10.0), 2.5, 8.0)


static func star_pixels(star: Dictionary) -> float:
	var radius: Variant = star.get("radius_rsun")
	var value := float(radius) if radius != null else (0.1 if star["kind"] == "Brown dwarf" else 0.01)
	return clampf(8.0 + 3.0 * log(maxf(value, 1e-5)) / log(10.0), 3.0, 15.0)


func bodies_in_frame() -> Array[Dictionary]:
	## Everything drawn and selectable in the chosen frame: stars, this host's planets and belts.
	var result: Array[Dictionary] = []
	if record.is_empty():
		return result
	var positions := star_positions()
	var centre := frame_centre(positions)
	var hosts: Array = record["hosts"]
	for star: Dictionary in record["stars"]:
		var component := int(star["component"])
		var own := 0
		for host: Dictionary in hosts:
			if host["components"] == [component]:
				own = int(host["planets"])
		result.append({"kind": "star", "key": "star:%d" % component, "data": star, "au": positions[component] - centre,
				"pixels": star_pixels(star), "color": STAR_COLORS.get(star["kind"], INK), "planets": own})
	for planet: Dictionary in host_planets():
		var display: Dictionary = planet["display"]
		var au := kepler_position(float(planet["semimajor_au"]), float(planet["eccentricity"]),
				float(planet["period_days"]), float(display["periapse_deg"]), float(display["mean_anomaly_deg"]), time_days)
		result.append({"kind": "planet", "key": "planet:" + str(planet["designation"]), "data": planet, "au": au,
				"pixels": planet_pixels(float(planet["radius_earth"])), "color": world_color(planet["description"])})
	var belts := host_belts()
	for index in belts.size():
		var belt: Dictionary = belts[index]
		result.append({"kind": "belt", "key": "belt:%d" % index, "data": belt, "au": Vector2.ZERO, "pixels": 0.0,
				"color": BELT_COLORS.get(belt["composition"], MUTED)})
	return result


func body_at(pixel: Vector2) -> Dictionary:
	var best: Dictionary = {}
	var best_distance := 12.0
	for body: Dictionary in _bodies:
		if body["kind"] == "belt":
			continue
		var distance := pixel.distance_to(body_pixel(body)) - float(body["pixels"]) * 0.5
		if distance < best_distance:
			best_distance = distance
			best = body
	if not best.is_empty():
		return best
	var radius := pixel.distance_to(to_screen(Vector2.ZERO))
	for body: Dictionary in _bodies:
		if body["kind"] == "belt":
			var belt: Dictionary = body["data"]
			if radius >= screen_radius(float(belt["inner_au"])) - 4 and radius <= screen_radius(float(belt["outer_au"])) + 4:
				return body
	return {}


func select_body(body: Dictionary) -> void:
	selected_key = body.get("key", "")
	if body.get("kind") == "star":
		var component := int(body["data"]["component"])
		var hosts: Array = record["hosts"]
		var components: Array = current_host()["components"]
		if not components.has(component):
			for index in hosts.size():
				if hosts[index]["components"] == [component]:
					set_host(index)
					break
	body_selected.emit(body)
	queue_redraw()


func _process(delta: float) -> void:
	if not is_visible_in_tree() or record.is_empty():
		return
	time_days += delta * speed
	_bodies = bodies_in_frame()
	queue_redraw()


func _gui_input(event: InputEvent) -> void:
	if record.is_empty():
		return
	if event is InputEventMouseButton and event.pressed:
		if event.button_index == MOUSE_BUTTON_LEFT:
			grab_focus()
			_bodies = bodies_in_frame()
			var body := body_at(event.position)
			if not body.is_empty():
				select_body(body)
			accept_event()
		elif event.button_index in [MOUSE_BUTTON_WHEEL_UP, MOUSE_BUTTON_WHEEL_DOWN]:
			zoom_by(1.25 if event.button_index == MOUSE_BUTTON_WHEEL_UP else 1.0 / 1.25)
			accept_event()
	elif event is InputEventMouseMotion:
		var body := body_at(event.position)
		var key: String = body.get("key", "")
		if key != _hover_key:
			_hover_key = key
			tooltip_text = _describe(body)
			queue_redraw()
	elif event is InputEventKey and event.pressed and not event.echo:
		if event.keycode == KEY_ESCAPE:
			back_requested.emit()
			accept_event()
		elif event.keycode in [KEY_EQUAL, KEY_PLUS, KEY_MINUS]:
			zoom_by(1.25 if event.keycode != KEY_MINUS else 1.0 / 1.25)
			accept_event()


static func _describe(body: Dictionary) -> String:
	if body.is_empty():
		return ""
	var data: Dictionary = body["data"]
	match body["kind"]:
		"star":
			return "Star %s · %s" % [data["letter"], data["name"]]
		"planet":
			return "%s · %s" % [data["designation"], data["description"]]
		_:
			return "%s · %s–%s AU" % [data["description"], NumberFormat.sig(data["inner_au"], 2), NumberFormat.sig(data["outer_au"], 2)]


# --- Drawing -----------------------------------------------------------------------------------

func _draw() -> void:
	draw_rect(Rect2(Vector2.ZERO, size), BACKGROUND)
	var font := get_theme_default_font()
	if record.is_empty():
		draw_string(font, size * 0.5 - Vector2(160, 0), status_text, HORIZONTAL_ALIGNMENT_CENTER, 320, 15, MUTED)
		return
	if _bodies.is_empty():
		_bodies = bodies_in_frame()
	var centre := to_screen(Vector2.ZERO)
	_draw_rings(font, centre)
	var host := current_host()
	var zone: Variant = host.get("habitable_zone_au")
	if zone is Dictionary:
		_draw_band(centre, float(zone["optimistic_inner"]), float(zone["optimistic_outer"]), HZ_OPTIMISTIC)
		_draw_band(centre, float(zone["conservative_inner"]), float(zone["conservative_outer"]), HZ_CONSERVATIVE)
	_draw_dashed_circle(centre, screen_radius(float(host["snow_line_au"])), Color(SNOW, 0.45))
	for body: Dictionary in _bodies:
		if body["kind"] == "belt":
			_draw_belt(body)
	for track in star_tracks():
		_draw_orbit(track["orbit"], float(track["scale"]), Color(MUTED, 0.55 if track["exact"] else 0.3))
	for body: Dictionary in _bodies:
		if body["kind"] == "planet":
			var planet: Dictionary = body["data"]
			var orbit := {"semimajor_au": planet["semimajor_au"], "eccentricity": planet["eccentricity"],
					"display": planet["display"]}
			var highlight: bool = body["key"] == selected_key
			_draw_orbit(orbit, 1.0, Color(SELECTED, 0.8) if highlight else Color(body["color"], 0.35))
	var labelled := _bodies.size() <= 24
	for body: Dictionary in _bodies:
		if body["kind"] == "belt":
			continue
		var pixel := body_pixel(body)
		var radius := float(body["pixels"])
		if body["kind"] == "planet":
			var planet: Dictionary = body["data"]
			if planet["rings"] != "none":
				_draw_ring_system(pixel, radius, planet["rings"] == "bright")
		draw_circle(pixel, radius, body["color"], true, -1.0, true)
		if body["key"] == selected_key or body["key"] == _hover_key:
			draw_arc(pixel, radius + 4, 0, TAU, 32, SELECTED, 1.5, true)
		var text := ""
		if body["kind"] == "star":
			text = str(body["data"]["letter"]) if record["stars"].size() > 1 else ""
			if int(body["planets"]) > 0 and not current_host()["components"].has(int(body["data"]["component"])):
				text += " · %d planets" % int(body["planets"])
			var away: float = body["au"].length()
			if screen_radius(away) > edge_radius():
				text += " · %s AU away" % NumberFormat.sig(away, 2)
		elif labelled:
			var planet: Dictionary = body["data"]
			text = str(planet["designation"])
			var moons: int = planet["moons"].size()
			if moons > 0:
				text += " · %d moon%s" % [moons, "" if moons == 1 else "s"]
		if not text.is_empty():
			var width := font.get_string_size(text, HORIZONTAL_ALIGNMENT_LEFT, -1, 12).x
			var at := pixel + Vector2(radius + 4, 4)
			if at.x + width > size.x - 6:
				at.x = pixel.x - radius - 4 - width
			draw_string(font, at, text, HORIZONTAL_ALIGNMENT_LEFT, -1, 12, INK)
	_draw_legend(font)


func _draw_rings(font: Font, centre: Vector2) -> void:
	var decade := floori(log(r0()) / log(10.0))
	while pow(10.0, decade) <= r_max * 1.6:
		var au := pow(10.0, decade)
		if au >= r0() * 3.0:
			var radius := screen_radius(au)
			draw_arc(centre, radius, 0, TAU, 128, RING, 1.0, true)
			var label := NumberFormat.sig(au, 1) + " AU"
			draw_string(font, centre + Vector2(radius + 3, -3), label, HORIZONTAL_ALIGNMENT_LEFT, -1, 11, MUTED)
		decade += 1


func _draw_band(centre: Vector2, inner_au: float, outer_au: float, color: Color) -> void:
	var inner := screen_radius(inner_au)
	var outer := screen_radius(outer_au)
	if outer - inner > 0.5:
		draw_arc(centre, (inner + outer) * 0.5, 0, TAU, 128, color, outer - inner, true)


func _draw_dashed_circle(centre: Vector2, radius: float, color: Color) -> void:
	var segments := 72
	for i in range(0, segments, 2):
		draw_arc(centre, radius, TAU * i / segments, TAU * (i + 1) / segments, 4, color, 1.0, true)


func _draw_orbit(orbit: Dictionary, scale: float, color: Color) -> void:
	var display: Dictionary = orbit["display"]
	var points := PackedVector2Array()
	var e := clampf(float(orbit["eccentricity"]), 0.0, 0.999)
	for i in 161:
		var big_e := TAU * i / 160.0
		points.append(to_screen(_orbit_point(float(orbit["semimajor_au"]), e, float(display["periapse_deg"]), big_e) * scale))
	draw_polyline(points, color, 1.0, true)


func _draw_belt(body: Dictionary) -> void:
	var belt: Dictionary = body["data"]
	var mass := maxf(float(belt["mass_earth"]), 1e-12)
	var count := clampi(int(90.0 + 45.0 * log(mass / 1e-4) / log(10.0)), 30, 420)
	var alpha := 0.75 if belt["game_belt"] else 0.35
	var random := RandomNumberGenerator.new()
	random.seed = hash(str(belt["inner_au"]) + str(belt["kind"]))
	var color: Color = body["color"]
	if body["key"] == selected_key or body["key"] == _hover_key:
		color = SELECTED
	for i in count:
		var r := lerpf(float(belt["inner_au"]), float(belt["outer_au"]), random.randf())
		var angle := random.randf() * TAU
		draw_circle(to_screen(Vector2.from_angle(angle) * r), 1.1, Color(color, alpha), true, -1.0, true)


func _draw_ring_system(pixel: Vector2, radius: float, bright: bool) -> void:
	var points := PackedVector2Array()
	for i in 49:
		var angle := TAU * i / 48.0
		points.append(pixel + Vector2(cos(angle) * radius * 2.1, sin(angle) * radius * 0.7))
	draw_polyline(points, Color("#e9dcc0", 0.85 if bright else 0.35), 1.5 if bright else 1.0, true)


func _draw_legend(font: Font) -> void:
	var lines := ["Distances on a log scale · body sizes exaggerated",
			"Green band: habitable zone for a circular orbit",
			"Dashed blue: formation snow line"]
	var y := size.y - 12.0 - 15.0 * (lines.size() - 1)
	for line: String in lines:
		draw_string(font, Vector2(12, y), line, HORIZONTAL_ALIGNMENT_LEFT, -1, 11, MUTED)
		y += 15.0
