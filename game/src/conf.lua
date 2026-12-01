function love.conf(t)
    t.identity = "beacon-ridge"
    t.version = "11.5"
    t.window.title = "Beacon Ridge"
    t.window.width, t.window.height = 640, 480
    t.window.fullscreen = os.getenv("BEACON_HANDHELD") == "1"
    t.window.fullscreentype = "desktop"
    t.window.resizable = true
    t.window.vsync = 1
    t.modules.physics = false
    t.modules.video = false
    -- The handheld launcher translates physical controls to keyboard events.
    t.modules.joystick = os.getenv("BEACON_HANDHELD") ~= "1"
end
