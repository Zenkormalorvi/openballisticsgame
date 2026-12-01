local Signals = require("signals")
local Course = {}
Course.__index = Course

-- Each instrument station has a fictional pulse delay and a marked target.
local stations = {
    {name="MIRROR INLET", elevation=120, x=344, y=282, radius=15, travel=0.36, swing=12},
    {name="CEDAR SOUND", elevation=640, x=259, y=249, radius=13, travel=0.48, swing=20},
    {name="COPPER PASS", elevation=1320, x=419, y=223, radius=11, travel=0.60, swing=24},
    {name="FROST BASIN", elevation=2050, x=292, y=242, radius=9, travel=0.70, swing=30},
    {name="SUMMIT RELAY", elevation=2940, x=364, y=197, radius=7, travel=0.80, swing=36}
}
Course.stations = stations

function Course.new()
    local self = setmetatable({index=1, zoom=1, moving=false, mist=false, log={}, count=0}, Course)
    self.links = {0,0,0,0,0}
    self.prism, self.wave = 1, 1
    self:select(1)
    return self
end

function Course:select(index)
    if self.pulse then return end
    self.index = (index-1) % #stations + 1
    self.station = stations[self.index]
    self.x, self.y = 320, 250
    self.clock, self.last = 0, nil
end

function Course:base(completed)
    local step=math.min(completed or self.links[self.index],2)
    local dx=({0,82,-65})[step+1]
    local dy=({0,-17,12})[step+1]
    return self.station.x+dx,self.station.y+dy
end
function Course:target(at)
    local s, t = self.station, at or self.clock
    local x,y=self:base()
    if not self.moving then return x,y end
    return x + s.swing * math.sin(t * 0.72), y + s.swing * 0.23 * math.sin(t * 1.05)
end

function Course:code()
    return Signals.code(self.index,self.links[self.index])
end

function Course:fire()
    if self.pulse then return false end
    self.pulse = {x=self.x, y=self.y, arrival=self.clock+self.station.travel,
        moving=self.moving, mist=self.mist, zoom=self.zoom, code=self:code(), prism=self.prism, wave=self.wave}
    return true
end

function Course:update(dt, dx, dy, fine)
    self.clock = self.clock + dt
    local speed = (fine and 40 or 140) / self.zoom
    self.x = math.max(8, math.min(632, self.x + dx * dt * speed))
    self.y = math.max(8, math.min(472, self.y + dy * dt * speed))
    local p = self.pulse
    if not p or self.clock < p.arrival then return end
    local tx, ty = self:target(p.arrival)
    local u, v = (p.x-tx)/self.station.radius, (p.y-ty)/self.station.radius
    self.count = self.count + 1
    local sample = {id=self.count, station=self.index, u=u, v=v,
        moving=p.moving, mist=p.mist, zoom=p.zoom, contact=u*u+v*v <= 1}
    sample.x, sample.y = p.x, p.y
    sample.code, sample.prism, sample.wave = p.code.name, p.prism, p.wave
    sample.matched = p.prism==p.code.prism and p.wave==p.code.wave
    sample.linked = sample.contact and sample.matched and self.links[self.index]<3
    if sample.linked then self.links[self.index]=self.links[self.index]+1 end
    sample.completed = sample.linked and self.links[self.index]==3
    self.returnTime = self.clock
    table.insert(self.log,sample)
    if #self.log > 60 then table.remove(self.log,1) end
    self.last, self.pulse = sample, nil
    return sample
end
return Course
