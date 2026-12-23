// The local file cannot load the module graph or the same-origin review API.
if (location.protocol === "file:") {
  location.replace("http://127.0.0.1:8765/workbench?view=results");
}
