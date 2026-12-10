extends RefCounted

var data: Dictionary


func _init(index: Dictionary) -> void:
	data = index


func sector_at(point: Vector3) -> Dictionary:
	if data.is_empty() or not point.is_finite():
		return {}
	var edge := float(data["root_size_pc"])
	var lower := Vector3.ONE * float(data["root_min_pc"])
	for axis in 3:
		if point[axis] < lower[axis] or point[axis] >= lower[axis] + edge:
			return {}
	var node: Variant = data["root"]
	while node != null and edge > float(data["leaf_size_pc"]):
		edge *= 0.5
		var child := 0
		for axis in 3:
			if point[axis] >= lower[axis] + edge:
				child |= 1 << axis
				lower[axis] += edge
		node = node[1][child]
	if node == null:
		return {}
	return {"lower_pc": lower, "edge_pc": edge, "luminosity": node[0], "bright_stars": node[1]}


func bright_stars() -> Array:
	var stars: Array = []
	if not data.is_empty():
		_collect(data["root"], int(data["root_size_pc"]), int(data["leaf_size_pc"]), stars)
	return stars


func _collect(node: Array, edge: int, leaf_edge: int, stars: Array) -> void:
	if edge == leaf_edge:
		stars.append_array(node[1])
		return
	for child: Variant in node[1]:
		if child != null:
			_collect(child, edge >> 1, leaf_edge, stars)
