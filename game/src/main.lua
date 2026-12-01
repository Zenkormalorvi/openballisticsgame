local Course=require("course")
local landscape=require("landscape")
local atmosphere=require("atmosphere")
local optics=require("optics")
local g=love.graphics
local W,H=640,480
local dark={.075,.12,.125}
local cream={.96,.94,.86}
local muted={.70,.79,.75}
local accent={.99,.70,.42}
local handheld=os.getenv("BEACON_HANDHELD")=="1"
local mode,run,backdrop,report,selected,painted
local saveOK=true
local fonts={}
local function txt(str,x,y,size,col)
    g.setColor(col or cream); g.setFont(fonts[size]); g.print(str,x,y)
end
local function right(str,x,y,size,col)
    txt(str,x-fonts[size]:getWidth(str),y,size,col)
end
local function panel(x,y,w,h)
    g.setColor(dark[1],dark[2],dark[3],.95); g.rectangle("fill",x,y,w,h)
end
local function keyLabel(pc,pad) return handheld and pad or pc end

local function scoreLabel(shot)
    if shot.x then return "X" end
    return shot.value==0 and "M" or tostring(shot.value)
end
local function phaseLabel()
    local n=#run.shots
    if run:complete() then return "Card complete" end
    if n<Course.sighters then return string.format("Practice   %d of %d",n+1,Course.sighters) end
    return string.format("For record   %d of %d",n-Course.sighters+1,Course.forRecord)
end

local function newReportSound()
    local rate=22050
    local samples=love.sound.newSoundData(math.floor(rate*.34),rate,16,1)
    local rng=love.math.newRandomGenerator(71)
    local low=0
    for i=0,samples:getSampleCount()-1 do
        local t=i/rate
        local noise=rng:random()*2-1
        low=.75*low+.25*noise
        samples:setSample(i,noise*.29*math.exp(-120*t)+low*.60*math.exp(-17*t)+
            .16*math.sin(2*math.pi*72*t)*math.exp(-23*t))
    end
    return love.audio.newSource(samples)
end

function love.load()
    for _,size in ipairs({13,15,17,20,26,34}) do fonts[size]=g.newFont(size) end
    g.setDefaultFilter("nearest","nearest")
    backdrop=g.newCanvas(W,H)
    if love.audio then report=newReportSound() end
    mode,run,selected="brief",Course.new(1),0
end

local function record(shot)
    local path="match-shots.csv"
    if not love.filesystem.getInfo(path) then
        local ok=love.filesystem.write(path,"utc,venue,phase,shot,mark,points,card_total\n")
        if not ok then return false end
    end
    local n=#run.shots
    return love.filesystem.append(path,string.format("%s,%s,%s,%d,%s,%d,%d\n",
        os.date("!%Y-%m-%dT%H:%M:%SZ"),run.station.name,shot.practice and "practice" or "record",
        shot.practice and n or n-Course.sighters,scoreLabel(shot),shot.practice and 0 or shot.value,run.total))
end

function love.keypressed(key,_,held)
    if held then return end
    if key=="f11" and not handheld then
        love.window.setFullscreen(not love.window.getFullscreen(),"desktop")
        return
    end
    if mode=="brief" then
        if key=="left" or key=="right" then
            local d=key=="left" and -1 or 1
            run=Course.new((run.index-1+d)%#Course.stations+1)
        elseif key=="space" or key=="return" then mode="field"
        elseif key=="escape" then love.event.quit() end
    elseif mode=="field" then
        if key=="space" then
            local shot=run:fire()
            if shot then
                if report then report:stop(); report:play() end
                saveOK=record(shot); selected=#run.shots
            end
        elseif key=="z" then
            local nextZoom={[1]=5,[5]=10,[10]=1}
            run.zoom=nextZoom[run.zoom]
        elseif key=="tab" then mode="monitor"; selected=#run.shots
        elseif key=="return" or key=="escape" then mode="pause" end
    elseif mode=="monitor" then
        if key=="left" and selected>1 then selected=selected-1
        elseif key=="right" and selected<#run.shots then selected=selected+1
        elseif run:complete() and key=="return" then
            run=Course.new(run.index); mode="brief"; selected=0; saveOK=true
        elseif run:complete() and key=="escape" then love.event.quit()
        elseif not run:complete() and (key=="tab" or key=="escape" or key=="space" or key=="return") then mode="field" end
    elseif mode=="pause" then
        if key=="escape" then love.event.quit()
        elseif key=="space" or key=="return" then mode="field" end
    end
end
local padKeys={a="space",x="z",y="tab",start="return",back="escape",dpleft="left",dpright="right"}
function love.gamepadpressed(_,key)
    if padKeys[key] then love.keypressed(padKeys[key]) end
end
function love.focus(focused)
    if not focused and mode=="field" then mode="pause" end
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
    if mode~="field" then return end
    run:update(math.min(dt,.15),movement())
    if run:complete() and run.time>=run.readyAt then mode="monitor"; selected=#run.shots end
end

local function refreshBackdrop()
    if painted==run.index then return end
    g.push("all"); g.setCanvas(backdrop); g.origin()
    landscape.paint(run.station,run.index)
    g.setColor(.26,.32,.26)
    g.polygon("fill",255,300,318,281,371,273,419,274,456,268,515,254,640,251,640,303,516,289,473,295,419,296,339,290)
    g.pop(); painted=run.index
end

-- The identical target face is used for the paper and the monitor diagram.
local function face(x,y,r)
    g.setColor(.93,.91,.82); g.rectangle("fill",x-r*1.16,y-r*1.16,2.32*r,2.32*r)
    g.setColor(.12,.15,.15); g.circle("fill",x,y,r*.68)
    for _,ring in ipairs(Course.rings) do
        g.setColor(ring.radius<=.68 and {.81,.80,.72} or {.35,.37,.34})
        g.circle("line",x,y,r*ring.radius,56)
    end
end
local function field()
    local z=run.zoom
    local sx,sy=run:sight()
    local ox,oy=0,0
    if z>1 then ox,oy=320-sx*z,240-sy*z end
    local t=Course.target
    local recover=math.max(0,run.readyAt-run.time)
    g.push(); g.translate(ox,oy+recover*recover*7); g.scale(z)
    g.setColor(1,1,1); g.draw(backdrop)
    g.setColor(.26,.24,.18); g.rectangle("fill",t.x-9,t.y,2,25); g.rectangle("fill",t.x+7,t.y,2,25)
    g.setLineWidth(1/z); face(t.x,t.y,t.r); g.setLineWidth(1)
    local flap=math.sin(run.time*2+.6)*2+math.sin(run.time*3)
    g.setColor(.33,.32,.25); g.rectangle("fill",345,247,1,34)
    g.setColor(.74,.41,.24); g.polygon("fill",346,247,357,247+flap*.3,364,249+flap,357,251+flap,346,252)
    g.pop()
    local rx,ry=sx*z+ox,sy*z+oy
    if z==1 then optics.rifle({.49,.57,.56},recover)
    else
        g.setColor(.06,.09,.10,.63)
        for i=0,79 do
            local a,b=i*math.pi/40,(i+1)*math.pi/40
            g.polygon("fill",320+207*math.cos(a),240+207*math.sin(a),320+207*math.cos(b),240+207*math.sin(b),
                320+441*math.cos(b),240+441*math.sin(b),320+441*math.cos(a),240+441*math.sin(a))
        end
        g.setColor(.08,.10,.10); g.setLineWidth(3); g.circle("line",320,240,207,80); g.setLineWidth(1)
    end
    for _,d in ipairs({-1,1}) do
        local arm=z==1 and 12 or 37
        g.setColor(.12,.16,.16); g.setLineWidth(2)
        g.line(rx+d*3,ry,rx+d*arm,ry); g.line(rx,ry+d*3,rx,ry+d*arm)
        g.setLineWidth(1)
    end
    if recover>.49 then
        g.setColor(.12,.15,.15,(recover-.49)*3.3); g.rectangle("fill",0,0,W,H)
    end
    panel(12,12,193,49); txt(run.station.name,22,17,17); txt(phaseLabel(),22,40,13,muted)
    panel(12,420,225,49); txt(keyLabel("Z  Scope","X  Scope").."   ·   "..z.."x",22,426,15)
    txt(keyLabel("Space  Fire     Tab  Monitor","A  Fire     Y  Monitor"),22,448,13,muted)
end

local function brief()
    g.setColor(1,1,1); g.draw(backdrop)
    panel(22,69,401,316)
    txt("BEACON RIDGE",42,88,15,muted)
    txt("F-Class club match",40,118,34)
    txt("2 practice shots",42,184,20)
    txt("10 shots for record   ·   100 points possible",42,214,17)
    txt("VENUE   ‹   ›",42,273,13,muted); txt(run.station.name,42,294,20)
    txt(string.format("%.1f °C    %.0f hPa",atmosphere.temperature(run.station.elevation),
        atmosphere.pressure(run.station.elevation)),42,329,15,muted)
    panel(22,396,401,56)
    txt(keyLabel("Space  Take your place","A  Take your place"),41,404,20,accent)
    txt(keyLabel("Left / right  Venue     Esc  Quit","Left / right  Venue     Select  Quit"),42,432,13,muted)
end

local function monitor()
    g.clear(dark[1],dark[2],dark[3],1)
    txt("FIRING POINT MONITOR",18,15,15,muted)
    txt(run:complete() and "Final scorecard" or "Shot plot",17,39,26)
    right(run.station.name,620,20,17)
    local cx,cy,r=163,232,114
    face(cx,cy,r)
    for i,shot in ipairs(run.shots) do
        local scale=math.max(1,math.abs(shot.u)/1.12,math.abs(shot.v)/1.12)
        local x,y=cx+r*shot.u/scale,cy+r*shot.v/scale
        g.setColor(.09,.15,.15); g.circle("fill",x,y,5)
        g.setColor(shot.practice and {.56,.91,.85} or accent)
        if shot.practice then g.circle("line",x,y,3.5) else g.circle("fill",x,y,3.5) end
        if i==selected then
            g.setColor(.16,.20,.20); g.setLineWidth(3); g.circle("line",x,y,8)
            g.setLineWidth(1); g.setColor(1,.97,.86); g.circle("line",x,y,8)
        end
    end
    g.setColor(.56,.91,.85); g.circle("line",40,384,4)
    txt("Practice",51,375,15,muted)
    g.setColor(accent); g.circle("fill",147,384,4)
    txt("Record",158,375,15,muted)
    txt("MATCH TOTAL",320,100,13,muted); txt(string.format("%d / 100",run.total),318,120,34)
    right(string.format("%d X",run.xs),621,136,17,accent)
    txt("PRACTICE",320,178,13,muted)
    for i=1,2 do txt(run.shots[i] and scoreLabel(run.shots[i]) or "–",320+(i-1)*44,199,20) end
    txt("FOR RECORD",320,240,13,muted)
    for i=1,10 do
        local shot=run.shots[i+2]
        local x,y=320+((i-1)%5)*53,263+math.floor((i-1)/5)*31
        txt(shot and scoreLabel(shot) or "–",x,y,20)
    end
    local shot=run.shots[selected]
    if shot then
        local name=shot.practice and "Practice "..selected or "Record "..(selected-2)
        local value=shot.x and "X (10)" or shot.value==0 and "Miss" or tostring(shot.value)
        txt(name.."   ·   "..value,320,353,17,accent)
        txt("Left / right  Review shots",320,380,13,muted)
    else txt("Waiting for the first shot",320,353,15,muted) end
    if not saveOK then txt("CSV could not be saved",21,401,13,accent) end
    g.setColor(.3,.37,.35); g.line(19,427,621,427)
    if run:complete() then
        txt(keyLabel("Enter  New match","Start  New match"),20,443,17,accent)
        right(keyLabel("Esc  Quit","Select  Quit"),619,446,15,muted)
    else txt(keyLabel("Tab  Back to firing point","Y  Back to firing point"),20,443,17,accent) end
end

function love.draw()
    refreshBackdrop()
    local w,h=g.getDimensions()
    local s=math.min(w/W,h/H)
    g.clear(.055,.08,.08,1)
    g.push(); g.translate((w-W*s)/2,(h-H*s)/2); g.scale(s)
    if mode=="brief" then brief()
    elseif mode=="monitor" then monitor()
    else
        field()
        if mode=="pause" then
            panel(112,157,416,145); txt("Match paused",135,180,26)
            txt(keyLabel("Enter  Resume     Esc  Quit","Start  Resume     Select  Quit"),135,242,17,muted)
        end
    end
    g.pop()
end
