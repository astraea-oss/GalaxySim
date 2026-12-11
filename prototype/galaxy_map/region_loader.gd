extends Node

signal loaded(data: Dictionary)
signal failed(message: String)

const CACHE_LIMIT := 12

var _cache: Dictionary = {}
var _job := 0
var _running_key := ""
var _pending: Dictionary = {}
var _wanted := ""


func cancel_request() -> void:
	_wanted = ""
	_pending.clear()


func request(seed: String, centre: Vector2, radius: float, height: Variant = null) -> void:
	var key := "%s|%.5f|%.5f|%.3f|%s" % [seed, centre.x, centre.y, radius, str(height)]
	_wanted = key
	if _cache.has(key):
		_pending.clear()
		loaded.emit(_cache[key])
		return
	_pending = {"key": key, "seed": seed, "centre": centre, "radius": radius, "height": height}
	if _running_key == key:
		_pending.clear()
	elif _job == 0:
		_start_pending()


func _start_pending() -> void:
	if _pending.is_empty():
		return
	var job := _pending
	_pending = {}
	if not ClassDB.class_exists("GalaxyTools"):
		failed.emit("Build the galaxy generator first: cargo build -p gx_gd")
		return
	_running_key = job["key"]
	var centre: Vector2 = job["centre"]
	var args := PackedStringArray(["region", "--seed", job["seed"],
			"--centre", str(centre.x), str(centre.y), "--radius", str(job["radius"])])
	if job["height"] != null:
		args.append_array(["--height", str(job["height"])])
	# The Rust generator runs on its own worker thread; _process collects the result.
	_job = int(ClassDB.class_call_static("GalaxyTools", "start", args))


func _process(_delta: float) -> void:
	if _job == 0:
		return
	var text := str(ClassDB.class_call_static("GalaxyTools", "take", _job))
	if text.is_empty():
		return
	_job = 0
	var result := _parse(text)
	var key := _running_key
	_running_key = ""
	if result.has("data"):
		if _cache.size() >= CACHE_LIMIT:
			_cache.erase(_cache.keys()[0])
		_cache[key] = result["data"]
		if key == _wanted:
			loaded.emit(result["data"])
	elif key == _wanted:
		failed.emit(result["error"])
	_start_pending()


func _parse(text: String) -> Dictionary:
	var parsed: Variant = JSON.parse_string(text)
	if parsed is Dictionary and parsed.has("error"):
		return {"error": "Could not generate this region: %s" % parsed["error"]}
	if not parsed is Dictionary or not parsed.has("stars"):
		return {"error": "The generator returned an unreadable region catalogue."}
	return {"data": parsed}
