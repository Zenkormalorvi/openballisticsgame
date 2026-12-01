local Course = {}
Course.__index = Course

-- Distances are course tiles. Speeds, sizes and pulse delays are game tuning.
local stations = {
    {name="MIRROR INLET", elevation=120, span=36, x=344, y=282, radius=29, travel=0.36, swing=12},
    {name="CEDAR SOUND", elevation=640, span=52, x=259, y=249, radius=25, travel=0.48, swing=20},
    {name="COPPER PASS", elevation=1320, span=74, x=419, y=223, radius=22, travel=0.60, swing=24},
    {name="FROST BASIN", elevation=2050, span=96, x=292, y=242, radius=20, travel=0.70, swing=30},
    {name="SUMMIT RELAY", elevation=2940, span=122, x=364, y=197, radius=18, travel=0.80, swing=36}
}
function Course.new()
    local self = setmetatable({index=0, score=0, hits=0, bestRing=0}, Course)
    self:advance()
    return self
end
function Course:advance()
    self.index = self.index + 1
    self.station = stations[self.index]
    if not self.station then self.phase = "finished"; return end
    self.x, self.y = 320, 262
    self.clock, self.shots = 0, 3
    self.phase, self.feedback, self.pulse = "aim", nil, nil
end
function Course:target()
    local s, t = self.station, self.clock
    return s.x + s.swing * math.sin(t * 0.72), s.y + s.swing * 0.23 * math.sin(t * 1.05)
end
function Course:fire()
    if self.phase ~= "aim" then return end
    self.pulse = {x=self.x, y=self.y, age=0}
    self.shots = self.shots - 1
    self.phase, self.feedback = "flight", nil
end
function Course:update(dt, dx, dy, fine)
    if self.phase == "finished" then return end
    self.clock = self.clock + dt
    if self.phase == "aim" then
        local speed = fine and 46 or 138
        self.x = math.max(20, math.min(620, self.x + dx * dt * speed))
        self.y = math.max(78, math.min(391, self.y + dy * dt * speed))
    elseif self.phase == "flight" then
        local p, s = self.pulse, self.station
        p.age = p.age + dt
        if p.age >= s.travel then
            local x, y = self:target()
            local gap = math.sqrt((p.x-x)^2 + (p.y-y)^2) / s.radius
            local points = gap <= 0.32 and 100 or gap <= 0.66 and 60 or gap <= 1 and 30 or 0
            self.score = self.score + points
            if points > 0 then self.hits = self.hits + 1 end
            if points == 100 then self.bestRing = self.bestRing + 1 end
            self.feedback = {points=points, time=0, x=p.x, y=p.y}
            self.phase = "impact"
            return points
        end
    elseif self.phase == "impact" then
        self.feedback.time = self.feedback.time + dt
        if self.feedback.time >= 0.85 then
            if self.shots == 0 then self:advance() else self.phase = "aim" end
        end
    end
end
return Course
