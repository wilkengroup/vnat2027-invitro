
# make a small helper function to rename the time to something sensible
parse_time(s) = begin
    x = split(s, " min ")
    h = parse(Int, first(x))
    m = last(x) == "" ? 0 : parse(Int, string(first(split(last(x), " "))))
    h + m / 60
end
