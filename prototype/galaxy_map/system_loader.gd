extends Node
## Runs `prototype.galaxy_lab.system_view` (a system record or a region planet survey) on a worker thread.
## The latest request wins: an older job still finishes, but its result is only cached, not delivered.

signal loaded(key: String, data: Dictionary)
signal failed(key: String, message: String)

const CACHE_LIMIT := 24
const RUN_MODULE := "import runpy,sys; sys.path.insert(0,sys.argv.pop(1)); runpy.run_module(sys.argv.pop(1),run_name='__main__')"

var module := "prototype.galaxy_lab.system_view"

var _cache: Dictionary = {}
var _thread: Thread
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
	if _thread.start(_run.bind(workspace, module, job["arguments"])) != OK:
		_thread = null
		_running_key = ""
		failed.emit(job["key"], "Could not start the system generator.")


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
		if key == wanted:
			loaded.emit(key, result["data"])
	elif key == wanted:
		failed.emit(key, result["error"])
	_start_pending()


func _exit_tree() -> void:
	if _thread != null:
		_thread.wait_to_finish()


static func _run(workspace: String, module_name: String, arguments: PackedStringArray) -> Dictionary:
	var args := PackedStringArray(["-c", RUN_MODULE, workspace, module_name])
	args.append_array(arguments)
	var output: Array = []
	var interpreter := "python" if OS.get_name() == "Windows" else "python3"
	if OS.execute(interpreter, args, output) != 0 or output.is_empty():
		return {"error": "Could not generate this system. Check that Python 3 is available."}
	var parsed: Variant = JSON.parse_string(output[0])
	if not parsed is Dictionary:
		return {"error": "The simulator returned an unreadable system record."}
	if parsed.has("error"):
		return {"error": "The simulator could not find this system: %s" % parsed["error"]}
	return {"data": parsed}
