local Course = require("course")
local landscape = require("landscape")
local atmosphere = require("atmosphere")
local g = love.graphics
local W,H = 640,480
local ink,cream,mint,orange = {0.06,0.13,0.15},{0.98,0.95,0.85},{0.62,0.85,0.77},{1,0.60,0.32}
local mode,run,backdrop,painted
local setting,selected,saved = 1,0,true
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
    mode,run="setup",Course.new()
    backdrop=g.newCanvas(W,H)
    tone("fire",420,320,0.11); tone("return",330,370,0.09)
end

local function refreshLandscape()
    if painted==run.index or not run.station then return end
    g.push("all")
    g.setCanvas(backdrop); g.origin(); g.clear(0.08,0.15,0.17,1)
    landscape.paint(run.station,run.index)
    g.pop(); painted=run.index
end
local function zoom()
    run.zoom = run.zoom == 4 and 1 or run.zoom*2
end
local function configure(direction)
    if run.pulse then return end
    if setting==1 then run:select(run.index+direction)
    elseif setting==2 then run.moving=not run.moving; run.clock=0; run.last=nil
    elseif setting==3 then run.mist=not run.mist end
end
function love.keypressed(key,_,repeatKey)
    if repeatKey then return end
    if mode=="setup" then
        if key=="up" then setting=(setting-2)%3+1
        elseif key=="down" then setting=setting%3+1
        elseif key=="left" then configure(-1)
        elseif key=="right" then configure(1)
        elseif key=="space" or key=="return" then mode="view"
        elseif key=="escape" then love.event.quit() end
    elseif mode=="view" then
        if key=="space" and run:fire() then sound("fire")
        elseif key=="z" then zoom()
        elseif key=="tab" then selected=#run.log; mode="log"
        elseif key=="return" or key=="escape" then mode="setup" end
    elseif mode=="log" then
        if key=="left" and selected>1 then selected=selected-1
        elseif key=="right" and selected<#run.log then selected=selected+1
        elseif key=="tab" or key=="escape" or key=="space" or key=="return" then mode="view" end
    end
end
local gamepadKeys={a="space", x="z", y="tab", start="return", back="escape",
    dpup="up", dpdown="down", dpleft="left", dpright="right"}
function love.gamepadpressed(_,key)
    if gamepadKeys[key] then love.keypressed(gamepadKeys[key]) end
end
function love.focus(focused)
    if not focused and mode=="view" then mode="setup" end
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
local function record(entry)
    local file="observations.csv"
    if not love.filesystem.getInfo(file) then
        local ok=love.filesystem.write(file,"time_utc,reading,station,target,visibility,zoom,temperature_c,pressure_hpa,plate_x,plate_y,contact\n")
        if not ok then return false end
    end
    local s=Course.stations[entry.station]
    return love.filesystem.append(file,string.format("%s,%d,%s,%s,%s,%d,%.2f,%.2f,%.5f,%.5f,%s\n",
        os.date("!%Y-%m-%dT%H:%M:%SZ"),entry.id,s.name,entry.moving and "traverse" or "fixed",
        entry.mist and "mist" or "clear",entry.zoom,atmosphere.temperature(s.elevation),
        atmosphere.pressure(s.elevation),entry.u,entry.v,tostring(entry.contact)))
end
function love.update(dt)
    if mode~="view" then return end
    local entry=run:update(math.min(dt,0.15),movement())
    if entry then saved=record(entry); sound("return") end
end

local function plate()
    local x,y=run:target()
    local r=run.station.radius
    local s=run.station
    local rail=run.moving and s.swing+6 or r+4
    local baseY=s.y+r+(run.moving and s.swing*0.23 or 0)+5
    g.setColor(0.24,0.30,0.28)
    g.rectangle("fill",s.x-rail,baseY,rail*2,3)
    g.rectangle("fill",s.x-rail+3,baseY+2,2,5)
    g.rectangle("fill",s.x+rail-5,baseY+2,2,5)
    g.setColor(ink); g.rectangle("fill",x-1,y+r-1,2,baseY-y-r+4)
    g.circle("fill",x,y,r+1)
    g.setColor(0.86,0.84,0.73); g.circle("fill",x,y,r)
    g.setColor(0.23,0.28,0.26); g.circle("line",x,y,r*0.76)
    g.circle("fill",x,y,r*0.27)
    if run.last and run.last.contact then
        g.setColor(0.84,0.36,0.15)
        g.circle("fill",x+run.last.u*r,y+run.last.v*r,1.2)
    end
end

local function viewfinder()
    -- Keep the sampled world position under the sight when switching zoom.
    local z=run.zoom
    local ox=math.max(W*(1-z),math.min(0,320-z*run.x))
    local oy=math.max(H*(1-z),math.min(0,230-z*run.y))
    g.push(); g.translate(ox,oy); g.scale(z)
    g.setColor(1,1,1); g.draw(backdrop); plate(); g.pop()
    if run.mist then
        g.setColor(0.77,0.80,0.78,0.39); g.rectangle("fill",0,56,W,341)
    end
    local x,y=ox+run.x*z,oy+run.y*z
    for _,width in ipairs({3,1}) do
        g.setColor(width==3 and ink or cream); g.setLineWidth(width)
        for _,d in ipairs({-1,1}) do
            g.line(x+d*5,y,x+d*19,y); g.line(x,y+d*5,x,y+d*19)
        end
    end
    g.setColor(cream); g.circle("fill",x,y,1)
    g.setColor(cream[1],cream[2],cream[3],0.7)
    for _,corner in ipairs({{16,71,1,1},{624,71,-1,1},{16,378,1,-1},{624,378,-1,-1}}) do
        local a,b,i,j=unpack(corner)
        g.line(a+i*12,b,a,b,a,b+j*12)
    end
end

local function header(title,detail)
    panel(0,0,W,58)
    words("BEACON RIDGE",17,9,18); words(title,18,34,13,mint)
    right(detail,621,19,16,cream)
end
local function view()
    viewfinder()
    header("FIELD INSTRUMENT", string.format("%02d   /   %s",run.index,run.station.name))
    panel(0,394,W,86)
    words("OPTIC",18,402,13,mint); words(run.zoom.."x",18,422,18)
    words("STATION AIR",106,402,13,mint)
    words(string.format("%.1f C   %.0f hPa",atmosphere.temperature(run.station.elevation),
        atmosphere.pressure(run.station.elevation)),106,422,18)
    local status="Ready"
    if run.pulse then status="Sampling..."
    elseif run.last then status=run.last.contact and "Plate contact" or "Off plate" end
    words("RECEIVER",363,402,13,mint); words(status,363,422,18)
    right(string.format("#%03d",run.count),620,422,18,orange)
    words(handheld and "A  Pulse    B  Fine    X  Zoom    Y  Notebook    Start  Setup"
        or "Space  Pulse    Shift  Fine    Z  Zoom    Tab  Notebook    Enter  Setup",18,456,14,mint)
end

local function setup()
    g.setColor(1,1,1); g.draw(backdrop); plate()
    header("STATION SETUP","FIELD SIMULATOR")
    panel(18,77,433,296)
    words("Range setup",34,87,26)
    words(string.format("%d m elevation    %.1f C    %.0f hPa",run.station.elevation,
        atmosphere.temperature(run.station.elevation),atmosphere.pressure(run.station.elevation)),35,128,16,mint)
    local rows={
        {"Station",run.station.name},{"Plate motion",run.moving and "Traverse" or "Fixed"},
        {"Visibility",run.mist and "Mist" or "Clear"}}
    for i,row in ipairs(rows) do
        local y=173+(i-1)*45
        if setting==i then
            g.setColor(0.16,0.25,0.25); g.rectangle("fill",31,y-4,407,35)
            g.setColor(orange); g.rectangle("fill",31,y-4,3,35)
        end
        words(row[1],42,y,16,mint); right(row[2],424,y,18,setting==i and cream or mint)
    end
    words(run.pulse and "Resume to finish the pending reading." or "Up / down to select. Left / right to change.",35,327,16,mint)
    panel(0,395,W,85)
    words(handheld and "A    Open instrument" or "Space    Open instrument",18,405,21,cream)
    words(handheld and "Select    Exit simulator" or "Esc    Exit simulator",19,449,14,mint)
end

local function plot(entry)
    local cx,cy,r=158,233,79
    g.setColor(0.11,0.19,0.20); g.rectangle("fill",22,95,273,279)
    g.setColor(0.34,0.43,0.42); g.line(34,cy,281,cy); g.line(cx,108,cx,361)
    g.setColor(0.65,0.71,0.64)
    g.circle("line",cx,cy,r); g.circle("line",cx,cy,0.76*r); g.circle("line",cx,cy,0.27*r)
    if not entry then return end
    -- Draw readings at true relative positions inside the plot. A clipped
    -- symbol on the border marks a reading outside the displayed area.
    for i=math.max(1,selected-11),selected do
        local e=run.log[i]
        if e.station==entry.station and e.moving==entry.moving and e.mist==entry.mist then
            local dx,dy=e.u*r,e.v*r
            local scale=math.max(1,math.abs(dx)/124,math.abs(dy)/125)
            local x,y=cx+dx/scale,cy+dy/scale
            g.setColor(i==selected and orange or mint)
            g.circle(i==selected and "fill" or "line",x,y,i==selected and 5 or 3)
            if scale>1 then g.circle("line",x,y,8) end
        end
    end
end
local function notebook()
    header("FIELD NOTEBOOK","SESSION READINGS")
    panel(0,58,W,422)
    local entry=run.log[selected]
    plot(entry)
    if entry then
        words(string.format("Reading %03d",entry.id),316,100,26)
        words(Course.stations[entry.station].name,317,148,16,mint)
        words(entry.contact and "Plate contact" or "Off plate",317,193,21,orange)
        words(entry.moving and "Traversing plate" or "Fixed plate",317,242,16)
        words((entry.mist and "Mist" or "Clear").."    /    "..entry.zoom.."x optic",317,274,16)
        words("Orange marks this reading.",317,337,14,mint)
    else
        words("No readings yet",316,150,26)
        words("Fire a pulse and wait",317,212,18,mint)
        words("for the receiver.",317,242,18,mint)
    end
    words("Left / right   Browse",22,404,16)
    right(handheld and "Y   Return to instrument" or "Tab   Return to instrument",617,404,16,cream)
    if entry then
        words(saved and "Readings saved to observations.csv" or "Storage unavailable for the last reading",22,449,14,mint)
    end
end

function love.draw()
    refreshLandscape()
    local w,h=g.getDimensions()
    local scale=math.min(w/W,h/H)
    g.clear(ink[1],ink[2],ink[3],1)
    g.push(); g.translate((w-W*scale)/2,(h-H*scale)/2); g.scale(scale)
    if mode=="setup" then setup()
    elseif mode=="view" then view()
    else notebook() end
    g.pop()
end
