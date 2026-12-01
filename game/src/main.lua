local Course = require("course")
local landscape = require("landscape")
local atmosphere = require("atmosphere")
local g = love.graphics
local W,H = 640,480
local ink,cream,mint,orange = {0.06,0.13,0.15},{0.98,0.95,0.85},{0.62,0.85,0.77},{1,0.60,0.32}
local mode,run,backdrop,painted,best
local fonts,sounds = {},{}
local handheld = os.getenv("BEACON_HANDHELD") == "1"

local function words(str,x,y,size,color)
    g.setColor(color or cream); g.setFont(fonts[size]); g.print(str,x,y)
end
local function right(str,x,y,size,color)
    words(str,x-fonts[size]:getWidth(str),y,size,color)
end
local function panel(x,y,w,h)
    g.setColor(ink[1],ink[2],ink[3],0.96); g.rectangle("fill",x,y,w,h)
end
local function button(label,x,y)
    local f=fonts[14]
    local width=math.max(29,f:getWidth(label)+12)
    g.setColor(0.97,0.66,0.38); g.rectangle("fill",x,y,width,22,3)
    words(label,x+(width-f:getWidth(label))/2,y+2,14,ink)
    return x+width+10
end
local function tone(name,hz,endHz,duration)
    if not love.audio then return end
    local rate=22050
    local data=love.sound.newSoundData(math.floor(duration*rate),rate,16,1)
    local phase=0
    for i=0,data:getSampleCount()-1 do
        local t=i/data:getSampleCount()
        phase=phase+2*math.pi*(hz+(endHz-hz)*t)/rate
        data:setSample(i,0.13*math.sin(phase)*math.min(1,t*25)*(1-t)^2)
    end
    sounds[name]=love.audio.newSource(data)
end
local function sound(key)
    if sounds[key] then sounds[key]:stop(); sounds[key]:play() end
end
function love.load()
    g.setDefaultFilter("nearest","nearest")
    for _,s in ipairs({13,14,16,18,21,26,34,48}) do fonts[s]=g.newFont(s) end
    local savedScore=love.filesystem.read("best.txt")
    best=tonumber(savedScore) or 0
    mode,run="title",Course.new()
    backdrop=g.newCanvas(W,H)
    tone("fire",680,210,0.18); tone("hit",570,940,0.23); tone("miss",170,90,0.15)
end

local function refreshLandscape()
    if painted==run.index or not run.station then return end
    g.push("all")
    g.setCanvas(backdrop); g.origin(); g.clear(0.08,0.15,0.17,1)
    landscape.paint(run.station,run.index)
    g.pop(); painted=run.index
end
local function fireOrStart()
    if mode=="title" or mode=="result" then
        run,mode=Course.new(),"play"
    elseif mode=="pause" then
        mode="play"
    elseif mode=="play" and run.phase=="aim" then
        run:fire(); sound("fire")
    end
end
local function pause()
    if mode=="play" then mode="pause" elseif mode=="pause" then mode="play" end
end
local function leave()
    if mode=="pause" or mode=="result" or mode=="title" then love.event.quit() else pause() end
end
function love.keypressed(key,_,repeatKey)
    if repeatKey then return end
    if key=="space" then fireOrStart()
    elseif key=="return" then
        if mode=="title" or mode=="result" then fireOrStart() else pause() end
    elseif key=="escape" then leave() end
end
function love.gamepadpressed(_,key)
    if key=="a" then fireOrStart()
    elseif key=="start" then love.keypressed("return")
    elseif key=="back" then leave() end
end
function love.focus(focused)
    if not focused and mode=="play" then mode="pause" end
end
local function movement()
    local dx,dy=0,0
    local down=love.keyboard.isDown
    if down("left","a") then dx=dx-1 end
    if down("right","d") then dx=dx+1 end
    if down("up","w") then dy=dy-1 end
    if down("down","s") then dy=dy+1 end
    local fine=down("lshift","rshift")
    if love.joystick then
        local pad=love.joystick.getJoysticks()[1]
        if pad and pad:isGamepad() then
            local ax,ay=pad:getGamepadAxis("leftx"),pad:getGamepadAxis("lefty")
            if math.abs(ax)>0.2 then dx=dx+ax end
            if math.abs(ay)>0.2 then dy=dy+ay end
            if pad:isGamepadDown("dpleft") then dx=dx-1 end
            if pad:isGamepadDown("dpright") then dx=dx+1 end
            if pad:isGamepadDown("dpup") then dy=dy-1 end
            if pad:isGamepadDown("dpdown") then dy=dy+1 end
            fine=fine or pad:isGamepadDown("b")
        end
    end
    local norm=math.max(1,math.sqrt(dx*dx+dy*dy))
    return dx/norm,dy/norm,fine
end
function love.update(dt)
    if mode~="play" then return end
    local points=run:update(math.min(dt,0.06),movement())
    if points then sound(points>0 and "hit" or "miss") end
    if run.phase=="finished" then
        mode="result"
        if run.score>best then
            best=run.score; love.filesystem.write("best.txt",tostring(best))
        end
    end
end

local function beacon()
    local x,y=run:target()
    local r=run.station.radius
    g.setColor(0.11,0.20,0.22); g.circle("fill",x,y,r+2)
    g.setColor(orange); g.circle("fill",x,y,r)
    g.setColor(ink); g.circle("fill",x,y,r*0.66)
    g.setColor(cream); g.circle("fill",x,y,r*0.32)
    g.setColor(orange); g.polygon("fill",x-4,y-r-11,x+4,y-r-11,x,y-r-6)
end
local function sight()
    local x,y=run.x,run.y
    local function marks(width,col)
        g.setColor(col); g.setLineWidth(width)
        for _,d in ipairs({-1,1}) do
            g.line(x+d*7,y,x+d*18,y); g.line(x,y+d*7,x,y+d*18)
        end
    end
    marks(4,ink); marks(2,cream)
    g.setColor(ink); g.circle("fill",x,y,2); g.setColor(cream); g.points(x,y)
    if run.phase=="flight" then
        local f=run.pulse.age/run.station.travel
        g.setColor(mint[1],mint[2],mint[3],0.9); g.circle("line",x,y,7+(1-f)*50)
    elseif run.phase=="impact" then
        local f=run.feedback.time/0.85
        local c=run.feedback.points>0 and cream or orange
        g.setColor(c[1],c[2],c[3],1-f)
        g.circle("line",x,y,10+35*f)
    end
    g.setLineWidth(1)
end
local function hud()
    panel(0,0,W,60); words("BEACON RIDGE",18,8,21)
    words("SIGNAL COURSE",19,36,13,mint)
    local s=run.station
    words(string.format("%02d / 05",run.index),236,9,18,orange)
    words(s.name,236,36,13,cream)
    right(string.format("%04d",run.score),622,4,26); right("SCORE",622,36,13,mint)
    panel(0,404,W,76)
    words("DISTANCE",18,413,13,mint); words(s.span.." tiles",18,435,21)
    words("STATION AIR",172,413,13,mint)
    words(string.format("%.1f C",atmosphere.temperature(s.elevation)),172,435,21)
    local msg="PULSES"
    if run.phase=="flight" then msg="IN FLIGHT"
    elseif run.phase=="impact" then msg=run.feedback.points==0 and "MISSED" or "+"..run.feedback.points.." POINTS" end
    right(msg,621,413,14,run.phase=="impact" and orange or mint)
    for i=1,3 do
        if i<=run.shots then g.setColor(orange) else g.setColor(0.23,0.32,0.31) end
        g.rectangle("fill",553+(i-1)*24,445,19,8,2)
    end
end
local function controls()
    panel(0,404,W,76)
    words(handheld and "D-pad / stick   Aim" or "Arrows   Aim",19,414,16)
    words(handheld and "Hold B   Fine aim" or "Hold Shift   Fine aim",219,414,16)
    words(handheld and "Start   Pause" or "Enter   Pause",477,414,16)
    local labelX=button(handheld and "A" or "Space",19,446)
    words("Start course / fire pulse",labelX,447,16,mint)
end
local function title()
    panel(18,68,310,226)
    words("FIELD ARCADE",36,85,14,mint)
    words("BEACON",33,108,48); words("RIDGE",33,157,48,orange)
    words("Hit the distant signal discs.",36,229,18)
    words("Five stations. Three pulses each.",36,260,16,mint)
    controls()
end
local function overlay()
    g.setColor(0.03,0.08,0.10,0.60); g.rectangle("fill",0,0,W,H)
    panel(88,104,464,266)
    if mode=="pause" then
        words("BEACON RIDGE",115,132,16,mint); words("Course paused",112,165,34)
        words(handheld and "Start or A    Resume" or "Enter or Space    Resume",115,248,18,cream)
        words(handheld and "Select    Quit game" or "Esc    Quit game",115,296,18,mint)
    else
        words("FIVE STATIONS COMPLETE",115,125,14,mint)
        words(tostring(run.score).." points",112,152,34,orange)
        words(string.format("%d / 15 hits     %d bullseyes",run.hits,run.bestRing),115,219,21)
        words("Course best   "..best,115,259,18,mint)
        words(handheld and "A    Play again       Select    Quit" or "Space    Play again       Esc    Quit",115,321,16)
    end
end
function love.draw()
    refreshLandscape()
    local w,h=g.getDimensions()
    local scale=math.min(w/W,h/H)
    g.clear(ink[1],ink[2],ink[3],1)
    g.push(); g.translate((w-W*scale)/2,(h-H*scale)/2); g.scale(scale)
    g.setColor(1,1,1); g.draw(backdrop)
    if run.station then beacon() end
    if mode=="title" then title()
    elseif mode=="result" then overlay()
    else
        sight(); hud()
        if mode=="pause" then overlay() end
    end
    g.pop()
end
