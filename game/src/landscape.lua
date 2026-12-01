local atmosphere = require("atmosphere")
local g = love.graphics
local M = {}
local function color(r,b,c) g.setColor(r/255,b/255,c/255) end
local function ridge(points, r,b,c)
    color(r,b,c)
    local p = {}
    for i,v in ipairs(points) do p[i] = v end
    p[#p+1]=640; p[#p+1]=480; p[#p+1]=0; p[#p+1]=480
    g.polygon("fill",p)
end
local skyline = {0,236, 78,184, 101,192, 173,121, 194,136, 218,110, 257,162,
    282,147, 324,194, 357,162, 379,169, 446,93, 466,117, 482,111, 557,176,
    578,161, 640,212}
local function pine(x,y,h)
    g.rectangle("fill",x-h*0.035,y-h*0.6,h*0.07,h*0.6)
    g.polygon("fill",x,y-h,x-h*0.18,y-h*0.42,x-h*0.085,y-h*0.45,
        x-h*0.25,y-h*0.18,x+h*0.25,y-h*0.18,x+h*0.085,y-h*0.45,x+h*0.18,y-h*0.42)
end
function M.paint(station, index)
    local temp = atmosphere.temperature(station.elevation)
    local cold = math.min(1, math.max(0, (15-temp)/20))
    local rng = love.math.newRandomGenerator(712 + index*19)
    for y=0,260,4 do
        local t = y/260
        color(70+176*t-18*cold,108+90*t,138+14*t+38*cold)
        g.rectangle("fill",0,y,640,4)
    end
    color(255,226,160); g.circle("fill",515-index*7,122,31)
    for i=1,15 do
        local x,y=rng:random(0,630),rng:random(66,177)
        color(215,201,184); g.rectangle("fill",x,y,rng:random(10,54),2)
    end
    ridge(skyline, 98-8*cold,119+10*cold,135+13*cold)
    local snow = 11 + cold*32
    for _,peak in ipairs({{173,121,0.96,0.71},{218,110,0.9,1.32},{446,93,1.14,1.2}}) do
        local x,y,left,right=unpack(peak)
        color(222,221+10*cold,201+33*cold)
        g.polygon("fill",x,y,x+snow/right,y+snow,x+5,y+snow*0.65,x,y+snow*0.8,
            x-5,y+snow*0.55,x-snow/left,y+snow)
    end
    ridge({0,206,56,187,113,213,182,195,243,225,295,201,359,218,413,189,473,203,533,170,640,196},65,99,113)
    ridge({0,228,68,207,134,230,204,219,265,241,338,225,415,236,492,213,555,220,640,199},48,83,89)
    color(78,133,139); g.rectangle("fill",0,249,640,165)
    for i=1,125 do
        local x,y=rng:random(0,640),rng:random(250,407)
        if x>397 and x<570 then color(185,175,140) else color(98,149,149) end
        g.rectangle("fill",x,y,rng:random(3,27)*(y/340),1)
    end
    ridge({0,260,66,265,117,282,187,289,124,298,46,297,0,306},38,69,67)
    ridge({0,373,77,349,148,363,218,371,283,396,419,395,501,353,580,329,640,317},27,58,58)
    for i=1,52 do
        local x=rng:random(-9,649)
        local y=386+15*math.sin(x*0.012)
        if x<123 or x>495 then
            color(25,54,54); pine(x,y, rng:random(39,99))
        end
    end
    ridge({0,380,78,364,165,385,277,403,381,398,484,389,553,368,640,373},19,41,44)
end
return M
