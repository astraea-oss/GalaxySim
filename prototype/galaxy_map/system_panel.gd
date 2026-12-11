extends VBoxContainer
## Sidebar tab for an open system: summary, orbit centres, the selected body's card and the history log.

signal host_chosen(index: int)

const NumberFormat = preload("res://number_format.gd")
const INK := Color("#e5f0f4")
const MUTED := Color("#a5bec9")

var title: Label
var facts: Label
var interest: RichTextLabel
var hosts: ItemList
var details: RichTextLabel
var history_toggle: Button
var history: RichTextLabel
var record: Dictionary = {}


func _ready() -> void:
	add_theme_constant_override("separation", 7)
	title = _label("No system open", 16, INK)
	add_child(title)
	facts = _label("Select a star in the Inspect tab and press Open system.", 13, MUTED)
	add_child(facts)
	interest = RichTextLabel.new()
	interest.bbcode_enabled = true
	interest.fit_content = true
	interest.scroll_active = false
	add_child(interest)
	hosts = ItemList.new()
	hosts.auto_height = true
	hosts.item_selected.connect(func(index: int) -> void: host_chosen.emit(index))
	add_child(hosts)
	var scroll := ScrollContainer.new()
	scroll.size_flags_vertical = Control.SIZE_EXPAND_FILL
	scroll.horizontal_scroll_mode = ScrollContainer.SCROLL_MODE_DISABLED
	add_child(scroll)
	var column := VBoxContainer.new()
	column.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	scroll.add_child(column)
	details = RichTextLabel.new()
	details.bbcode_enabled = true
	details.fit_content = true
	details.scroll_active = false
	details.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	column.add_child(details)
	history_toggle = Button.new()
	history_toggle.toggle_mode = true
	history_toggle.text = "Show history"
	history_toggle.toggled.connect(func(on: bool) -> void:
		history.visible = on
		history_toggle.text = "Hide history" if on else "Show history"
	)
	column.add_child(history_toggle)
	history = RichTextLabel.new()
	history.bbcode_enabled = true
	history.fit_content = true
	history.scroll_active = false
	history.visible = false
	history.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	column.add_child(history)


func _label(text: String, font_size: int, color: Color) -> Label:
	var label := Label.new()
	label.text = text
	label.autowrap_mode = TextServer.AUTOWRAP_WORD_SMART
	label.add_theme_font_size_override("font_size", font_size)
	label.add_theme_color_override("font_color", color)
	return label


func show_loading(text: String) -> void:
	record = {}
	title.text = text
	facts.text = ""
	interest.text = ""
	hosts.clear()
	details.text = ""
	history.text = ""


func set_record(data: Dictionary) -> void:
	record = data
	title.text = data["summary"]
	facts.text = "System %s · %.2f pc from Sol\nAge %.2f Gyr · Iron abundance %+.2f dex" % [
			data["id"], data["distance_pc"], data["age_gyr"], data["feh"]]
	interest.text = interest_text(data.get("interest", {}))
	hosts.clear()
	for host: Dictionary in data["hosts"]:
		var line := "%s · %d planet%s" % [host["label"], host["planets"], "" if int(host["planets"]) == 1 else "s"]
		if int(host["belts"]) > 0:
			line += ", %d belt%s" % [host["belts"], "" if int(host["belts"]) == 1 else "s"]
		hosts.add_item(line)
	details.text = "[color=#a5bec9]Click a star, planet or belt for details.[/color]"
	var lines: PackedStringArray = []
	for event: Dictionary in data["history"]:
		lines.append("[b]%s[/b] · %s" % [_time(event["myr"]), event["text"]])
	history.text = "\n".join(lines) if not lines.is_empty() else "No recorded events."


func select_host(index: int) -> void:
	if index < hosts.item_count:
		hosts.select(index)


func show_body(body: Dictionary) -> void:
	if body.is_empty():
		return
	var data: Dictionary = body["data"]
	match body["kind"]:
		"star":
			details.text = _star_card(data)
		"planet":
			details.text = _planet_card(data)
			var badges: Array = record.get("interest", {}).get("badges", {}).get(data["designation"], [])
			if not badges.is_empty():
				details.text += "\n[color=#ffce86]Notable: %s[/color]" % ", ".join(badges)
		_:
			details.text = _belt_card(data)


static func interest_text(result: Dictionary) -> String:
	if result.is_empty() or result.has("error"):
		return "[color=#a5bec9]Interest not scored%s[/color]" % (": " + str(result["error"]) if result.has("error") else "")
	var head := str(result["tier"]).capitalize() if str(result["tier"]) != "" else "Ordinary"
	var lines := ["[color=#ffce86][b]%s[/b][/color] · %s" % [head, result["rarity"]]]
	for reason: Dictionary in result["reasons"]:
		var where := " (%s)" % ", ".join(reason["where"]) if not reason["where"].is_empty() else ""
		lines.append("• %s%s · %s" % [reason["label"], where, reason["frequency"]])
	return "\n".join(lines)


static func _time(myr: Variant) -> String:
	if myr == null:
		return "Undated"
	var value := float(myr)
	if value >= 1000:
		return "%.2f billion years" % (value / 1000)
	if value >= 1:
		return "%.0f million years" % value
	return "Formation"


static func _sentence(text: String) -> String:
	return text.left(1).to_upper() + text.substr(1)


static func _sig(value: Variant, unit: String) -> String:
	return "unknown" if value == null else NumberFormat.sig(value) + unit


static func _num(value: Variant, format: String, fallback: String = "unknown") -> String:
	return fallback if value == null else format % float(value)


static func _star_card(star: Dictionary) -> String:
	var lines := ["[b]Star %s · %s[/b]" % [star["letter"], star["name"]],
			"Mass %.3f M☉ (%.3f at birth)" % [star["mass"], star["birth_mass"]],
			"Temperature %s · Luminosity %s" % [_num(star["temperature"], "%.0f K"), _sig(star["luminosity"], " L☉")],
			"Radius %s" % _sig(star["radius_rsun"], " R☉")]
	var orbit: Variant = star["orbit"]
	if orbit is Dictionary:
		var host: Array = orbit["host"]
		var around := "star A" if host.size() == 1 else "the A–B pair"
		lines.append("Orbits %s at %s AU (eccentricity %.2f, period %s)" % [around, NumberFormat.sig(orbit["semimajor_au"]),
				orbit["eccentricity"], _period(float(orbit["period_days"]))])
	return "\n".join(lines)


static func _period(days: float) -> String:
	if days < 2:
		return "%.1f hours" % (days * 24)
	if days < 400:
		return "%.1f days" % days
	return "%s years" % NumberFormat.sig(days / 365.25)


static func _planet_card(p: Dictionary) -> String:
	var mass := "%.2f M⊕" % p["mass_earth"] if float(p["mass_earth"]) < 50 else "%.2f Jupiter masses" % p["mass_jupiter"]
	var zone := {"conservative": "in the habitable zone", "optimistic": "at the edge of the habitable zone",
			"inner": "too hot for the habitable zone", "outer": "too cold for the habitable zone",
			"undefined": "habitable zone not defined for this star"}
	var lines := ["[b]%s · %s[/b]" % [p["designation"], p["description"]]]
	if p["potentially_habitable"]:
		lines.append("[color=#7fe4bf]Potentially habitable[/color]")
	lines.append_array([
			"%s · %.2f R⊕ · %s" % [mass, p["radius_earth"], p["bulk"]],
			"Density %.2f g/cm³ · Gravity %.2f g" % [p["density_g_cm3"], float(p["gravity_m_s2"]) / 9.81],
			"Orbit %s AU · eccentricity %.2f · year %s" % [NumberFormat.sig(p["semimajor_au"]), p["eccentricity"], _period(float(p["period_days"]))],
			"Starlight %s × Earth's · %s" % [NumberFormat.sig(p["flux_earth"]), zone.get(p["habitable_zone"], p["habitable_zone"])],
			"Equilibrium %s · Surface %s" % [_num(p["equilibrium_k"], "%.0f K"), _num(p["surface_k"], "%.0f K", "none")],
			"Air: %s · Surface: %s · Water: %s" % [p["atmosphere"], p["surface"], p["water"]],
			"Day %s · %s" % [_num(p["day_hours"], "%.1f hours", "none (locked)"), p["spin"]]])
	var moons: Array = p["moons"]
	if p["rings"] != "none":
		lines.append("%s rings%s" % [_sentence(str(p["rings"])), _num(p["ring_outer_rp"], " out to %.1f planet radii", "")])
	if moons.is_empty():
		lines.append("No large moons" + (" · %d small irregular moons" % p["irregular_moons"] if int(p["irregular_moons"]) > 0 else ""))
	else:
		lines.append("[b]Moons[/b]" + (" · plus %d small irregular moons" % p["irregular_moons"] if int(p["irregular_moons"]) > 0 else ""))
		for moon: Dictionary in moons:
			var volcanic := " · volcanic" if moon["volcanic"] else ""
			lines.append("  %s %s moon · %s R⊕ · %.1f planet radii out%s" % [moon["composition"], moon["origin"],
					NumberFormat.sig(moon["radius_earth"]), moon["distance_rp"], volcanic])
	return "\n".join(lines)


static func _belt_card(b: Dictionary) -> String:
	var lines := ["[b]%s[/b]" % _sentence(str(b["description"])),
			"%s–%s AU · %s" % [NumberFormat.sig(b["inner_au"]), NumberFormat.sig(b["outer_au"]), b["composition"]],
			"Mass %s (%s M⊕)" % [b["mass_label"], NumberFormat.sig(b["mass_earth"], 2)],
			"Temperature %s" % _num(b["temperature_k"], "%.0f K")]
	if int(b["large_bodies"]) > 0:
		lines.append("%d bodies larger than 100 km; largest about %.0f km" % [b["large_bodies"], b["largest_body_km"]])
	else:
		lines.append("No bodies larger than 100 km survive")
	if b["kind"] == "warm":
		lines.append("Warm belt at the formation snow line")
	return "\n".join(lines)
