local g = love.graphics
local Optics = {}

-- Angular ceramic shells, luminous cells and a suspended prism on the pulse rifle.
local function shape(c,...)
    g.setColor(c); g.polygon("fill",...)
end
local shadow={0.055,0.10,0.13}
local alloy={0.23,0.32,0.34}
local light={0.49,0.58,0.57}
local shell={0.69,0.37,0.19}
local copper={0.93,0.58,0.28}
function Optics.rifle(color,kick)
    g.push()
    g.translate(0,math.floor(kick*8))
    shape(shadow,382,341,400,336,468,362,487,352,536,363,570,384,619,391,658,430,655,491,506,491,437,405,421,394)
    shape(alloy,382,341,400,338,458,365,453,374,425,365,412,365)
    shape(light,385,341,398,340,454,365,450,367)
    for i=0,3 do
        local x,y=402+i*10,347+i*4
        shape(shadow,x,y,x+3,y-1,x+12,y+12,x+8,y+12)
    end
    shape(shell,422,367,447,365,512,391,531,414,522,429,476,410,441,392)
    shape(copper,427,368,446,367,503,391,492,395)
    shape(shadow,442,379,465,384,502,406,488,407,451,392)
    for i=0,3 do
        local x,y=452+i*9,383+i*5
        shape(color,x,y,x+5,y+2,x+7,y+5,x+1,y+3)
    end
    shape(alloy,476,412,506,407,537,418,574,456,544,476,515,456)
    shape(shadow,510,419,533,419,583,456,566,474,542,462)
    shape(shell,529,410,565,395,602,408,651,453,651,484,584,484,549,451)
    shape(copper,539,411,563,401,595,410,615,430,587,426)
    shape(alloy,529,439,548,441,590,483,556,485)
    shape(light,556,429,577,425,632,473,624,480)
    shape(shadow,469,357,486,350,525,366,543,389,523,398,489,381)
    shape(light,464,352,483,345,516,358,500,368,473,364)
    shape(alloy,463,355,474,365,502,374,509,367,482,353)
    g.setColor(shadow); g.ellipse("fill",521,373,24,20)
    g.setColor(light); g.ellipse("line",521,373,21,17)
    g.setColor(0.13,0.27,0.29); g.ellipse("fill",521,373,17,13)
    g.setColor(color); g.arc("line","open",521,373,10,3.5,5.7,18)
    g.circle("fill",523,371,2)
    g.pop()
end

function Optics.glyph(wave,x,y,size,color)
    g.setColor(color); g.setLineWidth(2)
    if wave==1 then g.circle("line",x,y,size)
    elseif wave==2 then
        g.line(x,y+size,x,y,x-size,y-size); g.line(x,y,x+size,y-size)
    else
        g.line(x-size,y+size*.6,x-size*.3,y+size*.6,x-size*.3,y-size*.5,x+size,y-size*.5)
    end
    g.setLineWidth(1)
end

function Optics.lens(x,y,color)
    g.setLineWidth(2)
    for i=0,3 do
        local angle=i*math.pi/2
        g.setColor(0.04,0.11,0.14,0.75)
        g.arc("line","open",x,y,91,angle+0.12,angle+1.42,32)
        g.setColor(color[1],color[2],color[3],0.85)
        g.arc("line","open",x,y,88,angle+0.45,angle+0.8,12)
    end
    g.setLineWidth(1)
end

function Optics.pulse(ax,ay,bx,by,f,color)
    local t=math.min(1,f*1.18)
    local x,y=ax+(bx-ax)*t,ay+(by-ay)*t
    local tail=math.max(0,t-0.16)
    local tx,ty=ax+(bx-ax)*tail,ay+(by-ay)*tail
    g.setColor(color[1],color[2],color[3],0.3); g.setLineWidth(6); g.line(tx,ty,x,y)
    g.setColor(color); g.setLineWidth(2); g.line(tx,ty,x,y)
    g.setColor(1,1,0.94); g.circle("fill",x,y,2); g.setLineWidth(1)
end

return Optics
