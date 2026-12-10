extends SubViewport

const POINT_SHADER = preload("res://map_point.gdshader")

var camera := Camera3D.new()
var _layers: Dictionary = {}


func _ready() -> void:
	own_world_3d = true
	transparent_bg = true
	render_target_update_mode = SubViewport.UPDATE_WHEN_VISIBLE
	camera.projection = Camera3D.PROJECTION_ORTHOGONAL
	camera.keep_aspect = Camera3D.KEEP_HEIGHT
	add_child(camera)
	camera.make_current()


static func world_point(planar_pc: Vector2, height_pc: float) -> Vector3:
	return Vector3(planar_pc.x, height_pc, -planar_pc.y)


func set_camera(dimensions: Vector2, scale: float, centre: Vector3, basis: Basis, local: bool) -> void:
	size = Vector2i(maxi(2, roundi(dimensions.x)), maxi(2, roundi(dimensions.y)))
	var distance := 1000.0 if local else 60000.0
	camera.near = 0.1 if local else 10.0
	camera.far = 3000.0 if local else 120000.0
	camera.size = float(size.y) / scale
	camera.transform = Transform3D(basis, centre + basis.z * distance)
	camera.force_update_transform()
	for layer: Dictionary in _layers.values():
		var material: ShaderMaterial = layer["material"]
		material.set_shader_parameter("diameter_pc", float(layer["diameter_px"]) / scale)


func set_layer(key: String, positions: PackedVector3Array, colors: PackedColorArray,
		diameter_px: float, size_factors: PackedFloat32Array = PackedFloat32Array()) -> void:
	var layer: Dictionary = _layers.get(key, {})
	if layer.is_empty():
		var material := ShaderMaterial.new()
		material.shader = POINT_SHADER
		var node := MultiMeshInstance3D.new()
		node.material_override = material
		node.cast_shadow = GeometryInstance3D.SHADOW_CASTING_SETTING_OFF
		add_child(node)
		layer = {"node": node, "material": material, "diameter_px": diameter_px}
		_layers[key] = layer

	var quad := QuadMesh.new()
	quad.size = Vector2.ONE
	var mesh := MultiMesh.new()
	mesh.transform_format = MultiMesh.TRANSFORM_3D
	mesh.use_colors = true
	mesh.mesh = quad
	mesh.instance_count = positions.size()
	for index in positions.size():
		var factor := 1.0 if size_factors.is_empty() else size_factors[index]
		mesh.set_instance_transform(index, Transform3D(Basis.IDENTITY.scaled(Vector3.ONE * factor), positions[index]))
		mesh.set_instance_color(index, colors[index])
	var instance: MultiMeshInstance3D = layer["node"]
	instance.multimesh = mesh


func set_layer_visible(key: String, visible_layer: bool) -> void:
	if _layers.has(key):
		var node: MultiMeshInstance3D = _layers[key]["node"]
		node.visible = visible_layer
