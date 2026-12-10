extends Node

signal loaded(data: Dictionary)
signal failed(message: String)

const CACHE_LIMIT := 12
const RUN_MODULE := "import runpy,sys; sys.path.insert(0,sys.argv.pop(1)); runpy.run_module('prototype.galaxy_lab.inspection',run_name='__main__')"

var _cache: Dictionary = {}
var _thread: Thread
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
	elif _thread == null:
		_start_pending()


func _start_pending() -> void:
	if _pending.is_empty():
		return
	var job := _pending
	_pending = {}
	_running_key = job["key"]
	var workspace := ProjectSettings.globalize_path("res://").path_join("../..").simplify_path()
	_thread = Thread.new()
	var error := _thread.start(_run.bind(workspace, job))
	if error != OK:
		_thread = null
		_running_key = ""
		failed.emit("Could not start the region catalogue.")


func _process(_delta: float) -> void:
	if _thread == null or _thread.is_alive():
		return
	var result: Dictionary = _thread.wait_to_finish()
	_thread = null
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


func _exit_tree() -> void:
	if _thread != null:
		_thread.wait_to_finish()


func _run(workspace: String, job: Dictionary) -> Dictionary:
	var centre: Vector2 = job["centre"]
	var args := PackedStringArray(["-c", RUN_MODULE, workspace, "--seed", job["seed"],
			"--centre", str(centre.x), str(centre.y), "--radius", str(job["radius"])])
	if job["height"] != null:
		args.append_array(["--height", str(job["height"])])
	var output: Array = []
	var interpreter := "python" if OS.get_name() == "Windows" else "python3"
	if OS.execute(interpreter, args, output) != 0 or output.is_empty():
		return {"error": "Could not generate this region. Check that Python 3 is available."}
	var parsed: Variant = JSON.parse_string(output[0])
	if not parsed is Dictionary or not parsed.has("stars"):
		return {"error": "The simulator returned an unreadable region catalogue."}
	return {"data": parsed}
