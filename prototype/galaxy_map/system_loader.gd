extends Node
## Runs the Rust generator (`GalaxyTools`: a system record, a region planet survey or a flight pack) on a Rust worker thread.
## The latest request wins: an older job still finishes, but its result is only cached, not delivered.

signal loaded(key: String, data: Dictionary)
signal failed(key: String, message: String)

const CACHE_LIMIT := 24

var _cache: Dictionary = {}
var _job := 0
var _running_key := ""
var _pending: Dictionary = {}
var wanted := ""


func cancel_request() -> void:
	wanted = ""
	_pending.clear()


func is_busy() -> bool:
	return not wanted.is_empty() and not _cache.has(wanted)


func request(key: String, arguments: PackedStringArray) -> void:
	wanted = key
	if _cache.has(key):
		_pending.clear()
		loaded.emit(key, _cache[key])
		return
	_pending = {"key": key, "arguments": arguments}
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
		failed.emit(job["key"], "Build the galaxy generator first: cargo build -p gx_gd")
		return
	_running_key = job["key"]
	# The Rust generator runs on its own worker thread; _process collects the result.
	_job = int(ClassDB.class_call_static("GalaxyTools", "start", job["arguments"]))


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
		if key == wanted:
			loaded.emit(key, result["data"])
	elif key == wanted:
		failed.emit(key, result["error"])
	_start_pending()


static func _parse(text: String) -> Dictionary:
	var parsed: Variant = JSON.parse_string(text)
	if not parsed is Dictionary:
		return {"error": "The generator returned an unreadable system record."}
	if parsed.has("error"):
		return {"error": "The generator could not find this system: %s" % parsed["error"]}
	return {"data": parsed}
