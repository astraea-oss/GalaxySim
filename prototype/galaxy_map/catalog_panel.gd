extends VBoxContainer

signal filters_changed(layer: String, star_kind: String)
signal inspect_requested(radius: float)
signal item_chosen(object: Dictionary)
signal open_system_requested(object: Dictionary)

const KIND_ORDER := ["O", "B", "A", "F", "G", "K", "M", "L", "Pre-main sequence",
		"Evolved", "Wolf–Rayet", "White dwarf", "Brown dwarf", "Neutron star", "Black hole"]
const LAYERS := ["All objects", "Stars", "Compact clusters", "Associations", "Saved builds", "Nebulae", "Bright stars",
		"Planetary systems", "Rogue planets", "Notable systems"]
const MUTED := Color("#a5bec9")
const StarChart = preload("res://star_chart.gd")
const NumberFormat = preload("res://number_format.gd")

var object_filter: OptionButton
var star_filter: OptionButton
var radius_picker: OptionButton
var inspect_button: Button
var object_status: Label
var sector_status: Label
var regional_groups: Label
var selection: RichTextLabel
var open_button: Button
var planet_status: Label
var statistics: Tree
var object_list: ItemList
var listing_status: Label

var catalogue: Dictionary = {}
var survey: Dictionary = {}
var _shown: Dictionary = {}
var groups: Array = []
var overview_nebulae: Array = []
var overview_bright: Array = []
var _listed: Array[Dictionary] = []


func _ready() -> void:
	add_theme_constant_override("separation", 7)
	var filters := HBoxContainer.new()
	add_child(filters)
	object_filter = _options(LAYERS)
	star_filter = _options(["All star types"] + KIND_ORDER)
	filters.add_child(object_filter)
	filters.add_child(star_filter)
	object_filter.item_selected.connect(func(_index: int) -> void: _filters_changed())
	star_filter.item_selected.connect(func(_index: int) -> void:
		if star_filter.selected > 0:
			object_filter.select(1)
		_filters_changed()
	)

	var inspect := HBoxContainer.new()
	radius_picker = _options(["2 pc", "5 pc", "10 pc", "20 pc"])
	radius_picker.select(2)
	inspect.add_child(radius_picker)
	inspect_button = Button.new()
	inspect_button.text = "Inspect focus"
	inspect_button.tooltip_text = "Generate stars around the centre of the moving grid."
	inspect_button.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	inspect_button.pressed.connect(func() -> void:
		inspect_requested.emit(float([2, 5, 10, 20][radius_picker.selected]))
	)
	inspect.add_child(inspect_button)
	add_child(inspect)

	object_status = _label("Select a location or a young group.")
	add_child(object_status)
	sector_status = _label("")
	sector_status.hide()
	add_child(sector_status)
	selection = RichTextLabel.new()
	selection.bbcode_enabled = true
	selection.fit_content = true
	selection.scroll_active = false
	selection.custom_minimum_size.y = 52
	selection.text = "[b]Object details[/b]\nSelect a marker or an object in the list."
	add_child(selection)
	open_button = Button.new()
	open_button.text = "Open system"
	open_button.tooltip_text = "Show this star's planets, moons, belts and history."
	open_button.hide()
	open_button.pressed.connect(func() -> void: open_system_requested.emit(_shown))
	add_child(open_button)
	regional_groups = _label("")
	regional_groups.hide()
	add_child(regional_groups)
	planet_status = _label("")
	planet_status.hide()
	add_child(planet_status)

	statistics = Tree.new()
	statistics.columns = 3
	statistics.column_titles_visible = true
	statistics.set_column_title(0, "Regional type")
	statistics.set_column_title(1, "Count")
	statistics.set_column_title(2, "Share")
	statistics.set_column_expand_ratio(0, 3)
	statistics.set_column_expand_ratio(1, 1)
	statistics.set_column_expand_ratio(2, 1)
	statistics.hide_root = true
	statistics.custom_minimum_size.y = 165
	statistics.item_activated.connect(_stat_selected)
	add_child(statistics)

	listing_status = _label("Objects in this view")
	add_child(listing_status)
	object_list = ItemList.new()
	object_list.size_flags_vertical = Control.SIZE_EXPAND_FILL
	object_list.custom_minimum_size.y = 75
	object_list.item_selected.connect(func(index: int) -> void: item_chosen.emit(_listed[index]))
	add_child(object_list)


func _label(text: String) -> Label:
	var label := Label.new()
	label.text = text
	label.autowrap_mode = TextServer.AUTOWRAP_WORD_SMART
	label.add_theme_font_size_override("font_size", 13)
	label.add_theme_color_override("font_color", MUTED)
	return label


func _options(values: Array) -> OptionButton:
	var option := OptionButton.new()
	option.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	for value: String in values:
		option.add_item(value)
	return option


func _stat_selected() -> void:
	var row := statistics.get_selected()
	if row != null:
		var index := KIND_ORDER.find(row.get_text(0))
		if index >= 0:
			object_filter.select(1)
			star_filter.select(index + 1)
			_filters_changed()


func _filters_changed() -> void:
	var layer: String = LAYERS[object_filter.selected]
	if layer not in ["All objects", "Stars"]:
		star_filter.select(0)
	filters_changed.emit(layer, "" if star_filter.selected == 0 else KIND_ORDER[star_filter.selected - 1])
	refresh_list()


func inspection_radius() -> float:
	return float([2, 5, 10, 20][radius_picker.selected])


func set_overview(nearby_groups: Array, clusters: int, associations: int,
		nearby_nebulae: Array, sector: Dictionary) -> void:
	catalogue = {}
	survey = {}
	planet_status.hide()
	groups = nearby_groups
	overview_nebulae = nearby_nebulae
	overview_bright = sector.get("bright_stars", [])
	sector_status.visible = not sector.is_empty()
	if sector_status.visible:
		var lower: Vector3 = sector["lower_pc"] / 1000.0
		sector_status.text = "%s kpc cube from X %.0f, Y %.0f, Z %.0f kpc\nEstimated stellar light %s" % [
				str(float(sector["edge_pc"]) / 1000.0), lower.x, lower.y, lower.z, _light_text(sector["luminosity"])]
		sector_status.tooltip_text = "Intrinsic light across all wavelengths, estimated from the stellar population."
	regional_groups.hide()
	statistics.clear()
	statistics.set_column_title(0, "Overview type")
	var root := statistics.create_item()
	var total := clusters + associations
	if total > 0:
		_stat_row(root, "Compact cluster", clusters, total, Color("#91d5ef"))
		_stat_row(root, "Association", associations, total, Color("#f0deaf"))
	object_status.text = "Overview catalogue · groups above 1,300 M☉"
	refresh_list()


func _stat_row(root: TreeItem, kind: String, count: int, total: int, color: Color) -> void:
	var row := statistics.create_item(root)
	row.set_text(0, kind)
	row.set_custom_color(0, color)
	row.set_text(1, str(count))
	row.set_text(2, "%.1f%%" % (100.0 * count / total))


func set_catalogue(data: Dictionary) -> void:
	catalogue = data
	survey = {}
	planet_status.text = "Surveying planets…"
	planet_status.show()
	sector_status.visible = data.has("luminosity_lsun")
	if sector_status.visible:
		sector_status.text = "Total stellar light %s" % _light_text(data["luminosity_lsun"])
		sector_status.tooltip_text = "Intrinsic light across all wavelengths from every generated object in this sphere."
	var total := 0
	for count in data["counts"].values():
		total += int(count)
	var centre: Array = data["centre_pc"]
	var age: Variant = data["median_age_gyr"]
	var age_text := " · Median age %.2f Gyr" % age if age != null else ""
	object_status.text = "%.0f pc sphere at X %.3f, Y %.3f kpc\nZ %.1f pc · %d objects%s" % [
			data["radius_pc"], float(centre[0]) / 1000, float(centre[1]) / 1000, centre[2], total, age_text]
	statistics.clear()
	statistics.set_column_title(0, "Regional type")
	var root := statistics.create_item()
	for kind: String in KIND_ORDER:
		var count := int(data["counts"][kind])
		if count > 0:
			_stat_row(root, kind, count, total, StarChart.STAR_COLORS.get(kind, Color("#dedbe6")))
	var grouped := [0, 0]
	for group: Dictionary in data["groups"]:
		grouped[int(group["kind"] == "Association")] += 1
	regional_groups.text = "%d cluster centres · %d association centres\n%.1f M☉ in stars and remnants" % [
			grouped[0], grouped[1], float(data["mass"])]
	regional_groups.show()
	refresh_list()


static func system_id_of(object: Dictionary) -> String:
	## A companion's ID appends its component number to the five-part system ID.
	var parts := str(object.get("id", "")).split(":")
	return ":".join(parts.slice(0, 5))


func set_survey(data: Dictionary) -> void:
	survey = data
	if data.is_empty():
		planet_status.text = "Surveying planets…"
		return
	var totals: Dictionary = data["totals"]
	var systems := int(totals.get("systems", 0))
	planet_status.text = ("%d of %d systems have planets · %d have belts\n%d with a world in the habitable zone "
			+ "(%d potentially habitable)\n%d notable systems (%d remarkable) · %s rogue planets") % [
			totals.get("with_planets", 0), systems, totals.get("with_belts", 0), totals.get("with_hz_world", 0),
			totals.get("with_potentially_habitable", 0), totals.get("notable", 0), totals.get("remarkable", 0),
			_thousands(int(data["rogue_count"]))]
	if data.get("interest_problem") != null:
		planet_status.text += "\nInterest scores unavailable: %s" % data["interest_problem"]
	planet_status.show()
	refresh_list()
	if not _shown.is_empty():
		show_object(_shown)


static func _thousands(value: int) -> String:
	var text := str(value)
	var out := ""
	while text.length() > 3:
		out = "," + text.right(3) + out
		text = text.left(text.length() - 3)
	return text + out


func refresh_list() -> void:
	if object_list == null:
		return
	object_list.clear()
	_listed.clear()
	var layer: String = LAYERS[object_filter.selected]
	if layer in ["Planetary systems", "Rogue planets", "Notable systems"]:
		if survey.is_empty():
			listing_status.text = "Surveying planets…" if not catalogue.is_empty() else "Inspect a region to survey its planets"
			return
		var key: String = {"Planetary systems": "planetary_systems", "Rogue planets": "rogues",
				"Notable systems": "notable_systems"}[layer]
		var objects: Array = survey.get(key, [])
		for object: Dictionary in objects:
			_add_object(object)
		if layer == "Notable systems":
			listing_status.text = "%d notable systems in this sphere, most unusual first" % objects.size()
		elif layer == "Planetary systems":
			listing_status.text = "%d nearest of %d systems with planets" % [objects.size(), survey["totals"].get("with_planets", 0)]
		else:
			listing_status.text = "%d nearest of %s rogue planets" % [objects.size(), _thousands(int(survey["rogue_count"]))]
		return
	if layer in ["Nebulae", "Bright stars"]:
		var is_overview := catalogue.is_empty()
		var objects: Array
		if layer == "Nebulae":
			objects = overview_nebulae if is_overview else catalogue.get("nebulae", [])
			listing_status.text = "%d emission nebulae %s" % [objects.size(),
					"within 1.25 kpc of the selection" if is_overview else "touching the sphere"]
		else:
			objects = overview_bright if is_overview else catalogue.get("bright_stars", [])
			listing_status.text = "%d %s" % [objects.size(),
					"bright stars indexed in this cube" if is_overview else "brightest stars in this sphere"]
		for object: Dictionary in objects:
			_add_object(object)
		return
	var kind: String = "" if star_filter.selected == 0 else KIND_ORDER[star_filter.selected - 1]
	var regional_stars: Array = catalogue.get("stars", [])
	var total := 0
	if layer in ["All objects", "Stars"]:
		for star: Dictionary in regional_stars:
			if kind.is_empty() or star["kind"] == kind:
				_add_object(star)
		if not catalogue.is_empty():
			if kind.is_empty():
				for count in catalogue["counts"].values():
					total += int(count)
			else:
				total = int(catalogue["counts"][kind])
	var shown := _listed.size()
	if layer in ["All objects", "Compact clusters", "Associations"]:
		for group: Dictionary in groups:
			if layer == "All objects" or (layer == "Associations") == (group["kind"] == "Association"):
				_add_object(group)
	if catalogue.is_empty():
		listing_status.text = "%d young groups within 1.25 kpc of the selected point" % _listed.size()
	else:
		listing_status.text = "%d of %d stars and remnants shown · %d groups" % [shown, total, _listed.size() - shown]


func _add_object(object: Dictionary) -> void:
	var label := "%s · %.2f M☉" % [object["kind"], float(object.get("mass", object.get("target_mass", 0)))]
	if object.has("rogue"):
		label = "%s · %s M⊕" % [str(object["label"]).left(1).to_upper() + str(object["label"]).substr(1), NumberFormat.sig(object["mass_earth"], 2)]
	elif object.has("summary") and LAYERS[object_filter.selected] == "Notable systems":
		label = "%s · %s" % [str(object["tier"]).capitalize(), object["reasons"][0] if not object["reasons"].is_empty() else object["kind"]]
	elif object.has("summary"):
		label = "%s · %d planet%s" % [object["kind"], object["planets"], "" if int(object["planets"]) == 1 else "s"]
	elif object.has("ionizing_stars"):
		label = "%s · %.1f pc radius" % [object["kind"], object["radius_pc"]]
	elif LAYERS[object_filter.selected] == "Bright stars":
		label = "%s · %s" % [object["kind"], _light_text(object["luminosity"])]
	var index := object_list.add_item(label)
	object_list.set_item_tooltip(index, str(object["id"]))
	_listed.append(object)


func show_object(object: Dictionary) -> void:
	_shown = object
	open_button.visible = object.has("birth_mass")
	if object.is_empty():
		selection.tooltip_text = ""
		selection.text = "[b]Object details[/b]\nSelect a marker or an object in the list."
		return
	selection.tooltip_text = "Generated object " + str(object["id"])
	var point: Array = object["pc"]
	var position := "X %.2f · Y %.2f · Z %.2f pc" % [point[0], point[1], point[2]]
	if object.has("rogue"):
		selection.text = "[b]%s[/b] · %s M⊕ · %.2f R⊕\nAbout %.0f K from its own internal heat · Age %.2f Gyr\n%s" % [
				str(object["label"]).left(1).to_upper() + str(object["label"]).substr(1), NumberFormat.sig(object["mass_earth"]),
				object["radius_earth"], object["temperature_k"], object["age_gyr"], position]
		return
	if object.has("ionizing_stars"):
		selection.text = "[b]%s[/b] · %.1f pc radius\nAge %.1f Myr · %d ionizing stars\n%s\nSource group %s" % [
				object["kind"], object["radius_pc"], 1000.0 * float(object["age_gyr"]),
				object["ionizing_stars"], position, object["group_id"]]
	elif object.has("birth_mass"):
		var temperature := " · %d K" % object["temperature"] if object["temperature"] != null else ""
		var brightness := " · Absolute G %.2f" % object["absolute_g"] if object["absolute_g"] != null else ""
		var source := "\nMember of group %s" % object["group_id"] if object["group_id"] != null else ""
		var light := " · " + _light_text(object["luminosity"]) if object.get("luminosity") != null else ""
		selection.text = "[b]%s[/b] · %.2f M☉%s\nAge %.3f Gyr · Iron abundance %.2f dex\n%s%s%s%s\n%s" % [
				object["kind"], object["mass"], temperature, object["age_gyr"], object["feh"], position, brightness, light, source,
				_system_line(object)]
	else:
		selection.text = "[b]%s[/b] · %.0f M☉ at birth\nAge %.1f Myr · Radius %.1f pc\n%s" % [
				object["kind"], object["target_mass"], float(object["age_gyr"]) * 1000, object["radius_pc"], position]


func _system_line(object: Dictionary) -> String:
	var row: Variant = survey.get("by_system", {}).get(system_id_of(object))
	if object.has("summary"):
		var text := "[color=#7fe4bf]%s[/color]" % object["summary"]
		if str(object.get("tier", "")) != "":
			text += "\n[color=#ffce86]%s: %s[/color]" % [str(object["tier"]).capitalize(), " · ".join(object["reasons"])]
		return text
	if row is Array:
		var text := "[color=#7fe4bf]%s[/color]" % row[3]
		if row.size() > 6 and str(row[5]) != "":
			text += "\n[color=#ffce86]%s: %s[/color]" % [str(row[5]).capitalize(), row[6]]
		return text
	if not catalogue.is_empty() and survey.is_empty():
		return "[color=#a5bec9]Surveying planets…[/color]"
	return "[color=#a5bec9]Open the system to see its planets.[/color]"


static func _light_text(light: float) -> String:
	if light >= 1e9:
		return "%.2f billion L☉" % (light / 1e9)
	if light >= 1e6:
		return "%.2f million L☉" % (light / 1e6)
	if light >= 100:
		return "%.0f L☉" % light
	return "%.2f L☉" % light
