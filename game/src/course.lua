local Course = {}
Course.__index = Course
Course.sighters = 2
Course.forRecord = 10
Course.stations = {
    {name="Mirror Inlet", elevation=120}, {name="Cedar Sound", elevation=640},
    {name="Copper Pass", elevation=1320}, {name="Frost Basin", elevation=2050},
    {name="Summit Ridge", elevation=2940}
}

-- A single sheet in scene coordinates. Both displays use this same ring geometry.
Course.target = {x=397,y=263,r=13}
Course.rings = {
    {radius=.09, value=10, x=true}, {radius=.21, value=10}, {radius=.36, value=9},
    {radius=.52, value=8}, {radius=.68, value=7}, {radius=.84, value=6}, {radius=1, value=5}
}

function Course.new(index)
    return setmetatable({index=index, station=Course.stations[index], shots={}, total=0, xs=0,
        x=Course.target.x-9,y=Course.target.y+4, zoom=1, time=0, readyAt=0}, Course)
end

function Course:complete()
    return #self.shots == Course.sighters+Course.forRecord
end

function Course:sight()
    -- Express the slight motion of the game cursor in pixels of the illustrated scene.
    return self.x + 1.3*math.sin(self.time*1.4)+.5*math.sin(self.time*2.4),
           self.y + 1.0*math.sin(self.time*.9)+.4*math.cos(self.time*2)
end

function Course:update(dt,dx,dy,fine)
    self.time=self.time+dt
    local speed=(fine and 18 or 80)/self.zoom
    self.x=math.max(265,math.min(495,self.x+dx*dt*speed))
    self.y=math.max(178,math.min(310,self.y+dy*dt*speed))
end

function Course:fire()
    if self:complete() or self.time<self.readyAt then return end
    local x,y=self:sight()
    local u,v=(x-self.target.x)/self.target.r,(y-self.target.y)/self.target.r
    local n=#self.shots+1
    local shot={u=u,v=v,practice=n<=self.sighters,value=0,x=false}
    local radius=math.sqrt(u*u+v*v)
    for _,ring in ipairs(self.rings) do
        if radius<=ring.radius then
            shot.value,shot.x=ring.value,ring.x==true
            break
        end
    end
    table.insert(self.shots,shot)
    if not shot.practice then
        self.total=self.total+shot.value
        if shot.x then self.xs=self.xs+1 end
    end
    self.readyAt=self.time+.65
    return shot
end

return Course
