extends VBoxContainer

signal builds_updated(sol_count: int)

## SM2's save, looked up beside this workspace (../SM2) or, when Galaxy Sim is SM2's submodule, in SM2 itself.
const SM2_SAVES := ["../SM2/godot/SaveData/world.json", "../godot/SaveData/world.json"]

var sol_build_count := 0
var saved_entities: Array[Dictionary] = []
var details: RichTextLabel
var build_list: ItemList
var status: Label


func _ready() -> void:
	add_theme_constant_override("separation", 8)
	status = Label.new()
	status.autowrap_mode = TextServer.AUTOWRAP_WORD_SMART
	add_child(status)
	var refresh := Button.new()
	refresh.text = "Refresh from save"
	refresh.pressed.connect(read_save)
	add_child(refresh)
	build_list = ItemList.new()
	build_list.size_flags_vertical = Control.SIZE_EXPAND_FILL
	build_list.custom_minimum_size.y = 140
	build_list.item_selected.connect(_show_build)
	add_child(build_list)
	details = RichTextLabel.new()
	details.bbcode_enabled = true
	details.fit_content = true
	details.scroll_active = false
	details.custom_minimum_size.y = 100
	add_child(details)
	read_save()


func read_save() -> void:
	saved_entities.clear()
	build_list.clear()
	sol_build_count = 0
	var workspace := ProjectSettings.globalize_path("res://").path_join("../..").simplify_path()
	var save_path := ""
	for candidate: String in SM2_SAVES:
		if FileAccess.file_exists(workspace.path_join(candidate).simplify_path()):
			save_path = workspace.path_join(candidate).simplify_path()
			break
	if save_path.is_empty():
		status.text = "No SM2 save found next to this workspace."
		details.text = ""
		builds_updated.emit(sol_build_count)
		return
	var world: Variant = JSON.parse_string(FileAccess.get_file_as_string(save_path))
	if not world is Dictionary or not world.get("ships") is Array:
		status.text = "Could not read the flagship save."
		details.text = ""
		builds_updated.emit(sol_build_count)
		return
	for entity: Variant in world["ships"]:
		if not entity is Dictionary or entity.get("is_asteroid", false):
			continue
		var blocks: Variant = entity.get("blocks")
		if not blocks is Array or blocks.is_empty():
			continue
		saved_entities.append(entity)
		var system := int(entity.get("travel_system_id", -1))
		var location := "Sol" if system == 1 else "Unmapped system"
		if system == 1:
			sol_build_count += 1
		build_list.add_item("%s · Build %d · %d blocks" % [location, int(entity["id"]), blocks.size()])
	status.text = "%d saved builds · %d at Sol\nRead from the flagship save." % [saved_entities.size(), sol_build_count]
	details.text = "Select a saved build."
	if not saved_entities.is_empty():
		build_list.select(0)
		_show_build(0)
	builds_updated.emit(sol_build_count)


func _show_build(index: int) -> void:
	var entity := saved_entities[index]
	var blocks: Array = entity["blocks"]
	var system := int(entity.get("travel_system_id", -1))
	var position: Array = entity.get("travel_system_position", [])
	var modes := ["Free", "Build", "Flight"]
	var mode := int(entity.get("mode", -1))
	var state: String = modes[mode] if mode >= 0 and mode < modes.size() else "Unknown"
	var location := "Sol" if system == 1 else "No address in this galaxy model"
	var position_text := ""
	if system == 1 and position.size() == 3:
		position_text = "\nLocal position  %.0f, %.0f, %.0f km" % [position[0], position[1], position[2]]
	details.text = "[b]Build %d[/b]\n%s · %d placed blocks\nSaved mode: %s%s" % [
			int(entity["id"]), location, blocks.size(), state, position_text]
