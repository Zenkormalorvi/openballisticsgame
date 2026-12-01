-- The relay authenticates an optical pulse by its colour and waveform.
local Signals = {
    prisms={"Amber","Jade","Violet"},
    waves={"Ring","Fork","Step"},
    colors={{1,0.67,0.29},{0.33,0.93,0.76},{0.82,0.67,1}},
    codes={
        {name="WREN",prism=2,wave=1},
        {name="IBIS",prism=1,wave=3},
        {name="KITE",prism=3,wave=2},
        {name="TERN",prism=2,wave=3},
        {name="LARK",prism=1,wave=2}
    }
}
function Signals.code(station,links)
    return Signals.codes[(station-1+math.min(links,2)*2)%#Signals.codes+1]
end
function Signals.outcome(e)
    if not e.contact then return "Off plate" end
    if not e.matched then return "Code mismatch" end
    if e.completed then return "Station online" end
    return e.linked and "Relay linked" or "Signal received"
end
return Signals
