extends VBoxContainer

signal filters_changed(layer: String, star_kind: String)
signal inspect_requested(radius: float)
signal item_chosen(object: Dictionary)

const KIND_ORDER := ["O", "B", "A", "F", "G", "K", "M", "L", "Pre-main sequence",
		"Evolved", "Wolf–Rayet", "White dwarf", "Brown dwarf", "Neutron star", "Black hole"]
const LAYERS := ["All objects", "Stars", "Compact clusters", "Associations", "Saved builds", "Nebulae", "Bright stars"]
const MUTED := Color("#a5bec9")
const StarChart = preload("res://star_chart.gd")

var object_filter: OptionButton
var star_filter: OptionButton
var radius_picker: OptionButton
var inspect_button: Button
var object_status: Label
var sector_status: Label
var regional_groups: Label
var selection: RichTextLabel
var statistics: Tree
var object_list: ItemList
var listing_status: Label

var catalogue: Dictionary = {}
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
	regional_groups = _label("")
	regional_groups.hide()
	add_child(regional_groups)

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


func refresh_list() -> void:
	if object_list == null:
		return
	object_list.clear()
	_listed.clear()
	var layer: String = LAYERS[object_filter.selected]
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
	if object.has("ionizing_stars"):
		label = "%s · %.1f pc radius" % [object["kind"], object["radius_pc"]]
	elif LAYERS[object_filter.selected] == "Bright stars":
		label = "%s · %s" % [object["kind"], _light_text(object["luminosity"])]
	var index := object_list.add_item(label)
	object_list.set_item_tooltip(index, str(object["id"]))
	_listed.append(object)


func show_object(object: Dictionary) -> void:
	if object.is_empty():
		selection.tooltip_text = ""
		selection.text = "[b]Object details[/b]\nSelect a marker or an object in the list."
		return
	selection.tooltip_text = "Generated object " + str(object["id"])
	var point: Array = object["pc"]
	var position := "X %.2f · Y %.2f · Z %.2f pc" % [point[0], point[1], point[2]]
	if object.has("ionizing_stars"):
		selection.text = "[b]%s[/b] · %.1f pc radius\nAge %.1f Myr · %d ionizing stars\n%s\nSource group %s" % [
				object["kind"], object["radius_pc"], 1000.0 * float(object["age_gyr"]),
				object["ionizing_stars"], position, object["group_id"]]
	elif object.has("birth_mass"):
		var temperature := " · %d K" % object["temperature"] if object["temperature"] != null else ""
		var brightness := " · Absolute G %.2f" % object["absolute_g"] if object["absolute_g"] != null else ""
		var source := "\nMember of group %s" % object["group_id"] if object["group_id"] != null else ""
		var light := " · " + _light_text(object["luminosity"]) if object.get("luminosity") != null else ""
		selection.text = "[b]%s[/b] · %.2f M☉%s\nAge %.3f Gyr · Iron abundance %.2f dex\n%s%s%s%s" % [
				object["kind"], object["mass"], temperature, object["age_gyr"], object["feh"], position, brightness, light, source]
	else:
		selection.text = "[b]%s[/b] · %.0f M☉ at birth\nAge %.1f Myr · Radius %.1f pc\n%s" % [
				object["kind"], object["target_mass"], float(object["age_gyr"]) * 1000, object["radius_pc"], position]


static func _light_text(light: float) -> String:
	if light >= 1e9:
		return "%.2f billion L☉" % (light / 1e9)
	if light >= 1e6:
		return "%.2f million L☉" % (light / 1e6)
	if light >= 100:
		return "%.0f L☉" % light
	return "%.2f L☉" % light
