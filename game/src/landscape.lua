local atmosphere = require("atmosphere")
local g = love.graphics
local Landscape = {}
local scenes = {
    {{77,125,146},{248,195,144},{80,117,125},{102,145,143}},
    {{72,129,146},{204,221,184},{65,111,115},{78,135,129}},
    {{98,106,145},{249,179,129},{121,108,122},{118,136,149}},
    {{96,133,168},{219,224,207},{96,127,151},{114,153,170}},
    {{68,83,128},{236,175,157},{103,106,141},{103,131,156}}
}
local function tint(c,delta,alpha)
    delta=delta or 0
    g.setColor((c[1]+delta)/255,(c[2]+delta)/255,(c[3]+delta)/255,alpha or 1)
end
local function ridge(points,c,delta)
    local p={}
    for i,v in ipairs(points) do p[i]=v end
    p[#p+1]=640; p[#p+1]=480; p[#p+1]=0; p[#p+1]=480
    tint(c,delta); g.polygon("fill",p)
end
local function tree(x,y,h)
    g.rectangle("fill",x-h*.027,y-h*.55,math.max(1,h*.054),h*.55)
    for i=1,3 do
        local tip=y-h+(i-1)*h*.20
        local half=h*(.084+i*.042)
        g.polygon("fill",x,tip,x-half,tip+h*.43,x,tip+h*.36,x+half,tip+h*.43)
    end
end
local function hills(base,amplitude,freq,index)
    local p={}
    for x=0,640,8 do
        p[#p+1]=x
        p[#p+1]=base+amplitude*(math.sin(x*freq+index)+0.4*math.sin(x*freq*2.73-index))
    end
    return p
end
function Landscape.paint(station,index)
    local sky,horizon,rock,water=unpack(scenes[index])
    local rng=love.math.newRandomGenerator(1771+index*317)
    local cold=math.min(1,(15-atmosphere.temperature(station.elevation))/20)
    for y=0,270,2 do
        local t=y/270
        g.setColor((sky[1]*(1-t)+horizon[1]*t)/255,(sky[2]*(1-t)+horizon[2]*t)/255,
            (sky[3]*(1-t)+horizon[3]*t)/255)
        g.rectangle("fill",0,y,640,2)
    end
    local sunX=525-index*20
    for i=6,1,-1 do
        g.setColor(1,.84,.61,.035); g.circle("fill",sunX,96,28+7*i)
    end
    g.setColor(1,.89,.69); g.circle("fill",sunX,96,27)
    for i=1,20 do
        local x,y=rng:random(-70,640),rng:random(38,155)
        g.setColor(.97,.89,.80,rng:random(9,23)/100)
        local width=rng:random(21,83)
        g.polygon("fill",x,y,x+width*.3,y-3,x+width*.63,y-2,x+width,y,x+width*.35,y+1)
    end
    ridge(hills(188,19,.021,index),rock,28)
    local x=-140
    while x<730 do
        local w=rng:random(163,237)
        local px=x+w*rng:random(33,65)/100
        local py=rng:random(85,154)
        local depth=241-py
        local left, right, spine = {}, {}, {}
        for j=0,12 do
            local f=j/12
            local y=py+depth*f
            left[j+1]=px-(px-x+30)*f+rng:random(-7,7)*math.sin(f*math.pi)
            right[j+1]=px+(x+w+30-px)*f+rng:random(-12,12)*math.sin(f*math.pi)
            spine[j+1]=px+(w*.08)*f+w*.13*math.sin(f*4.6)*f+rng:random(-5,5)*f
            if j>0 then
                local k=j+1
                local top=py+depth*(f-1/12)
                tint(rock,12)
                g.polygon("fill",left[k-1],top,spine[k-1],top,spine[k],y,left[k],y)
                tint(rock,-9)
                g.polygon("fill",spine[k-1],top,right[k-1],top,right[k],y,spine[k],y)
                local snowLine=math.floor(2+cold*3)
                if j<=snowLine then
                    g.setColor(.88,.89,.84)
                    g.polygon("fill",left[k-1],top,spine[k-1],top,spine[k],y,left[k],y)
                    g.setColor(.70,.79,.80)
                    g.polygon("fill",spine[k-1],top,right[k-1],top,right[k],y,spine[k],y)
                elseif j==snowLine+1 then
                    local lip=(spine[k-1]+left[k-1])/2
                    g.setColor(.88,.89,.84)
                    g.polygon("fill",left[k-1],top,spine[k-1],top,spine[k]-2,y+4,lip,top+2,left[k]+3,y)
                    g.setColor(.70,.79,.80)
                    g.polygon("fill",spine[k-1],top,right[k-1],top,right[k]-3,y-2,right[k-1]-2,top+3,spine[k]-2,y+4)
                elseif j%4==0 then
                    tint(rock,2)
                    g.polygon("fill",left[k-1]+3,top,spine[k-1]-3,top+1,left[k]+5,y+1)
                end
            end
        end
        x=x+w*.74
    end
    for layer=1,2 do
        local pts=hills(195+layer*15,10,.018+layer*.002,index+layer)
        ridge(pts,rock,-14*layer)
        tint(rock,-14*layer)
        for j=1,#pts-2,2 do
            for a=0,2 do tree(pts[j]+a*2.7,pts[j+1]+2,rng:random(3,8)) end
        end
    end
    for y=249,478,2 do
        tint(water,-(y-249)*.15); g.rectangle("fill",0,y,640,2)
    end
    for i=1,620 do
        local y=rng:random(250,473)
        local a=rng:random(-8,647)
        if math.abs(a-sunX)<(y-230)*.38 and i%3==0 then g.setColor(.99,.81,.58,.54)
        else tint(water,rng:random(-21,38),.72) end
        g.rectangle("fill",a,y,rng:random(2,14)*(y-150)/130,1)
    end
    tint({44,74,72})
    g.polygon("fill",0,269,52,264,108,271,147,286,204,292,160,299,79,295,0,307)
    local bank=hills(391,17,.012,index)
    ridge(bank,{37,63,61})
    for j=1,#bank-2,2 do
        local a,y=bank[j],bank[j+1]
        local h=rng:random(9,21)+math.max(0,130-math.min(a,640-a))*.42
        tint({35,62,60},rng:random(-4,5)); tree(a+rng:random(-4,4),y+4,h)
    end
    local front=hills(432,18,.014,index-.5)
    ridge(front,{28,48,49})
    for i=1,180 do
        local a=rng:random(0,639)
        local y=rng:random(459,482)
        tint({52,72,66},rng:random(-7,7))
        g.line(a,y,a+2,y-rng:random(2,6))
    end
end
return Landscape
