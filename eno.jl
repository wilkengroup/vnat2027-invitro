using CSV, DataFrames, DataFramesMeta, Statistics
using CurveFit
using CommonSolve: solve
using GLM

include("misc.jl")

# Absorbance of pep 1.4
extinction_coefficient = 1.4 * 0.294 # (path length corrected)
ec_eno_mm = 45655 * 2 # Da = g/mol, homodimer
vn_eno_mm = 45619 *2 # homodimer
pga_mm = 186.056

df = CSV.File("data/eno.csv") |> DataFrame
@rtransform!(df, :Time = parse_time(:Time))
@select!(df, Not(:Well))
df = stack(df, Not(:Time), variable_name = "Well", value_name = "Absorbance")

conc = Dict("A" => 0, "B" => 500, "C" => 1000, "D" => 2000, "E" => 4000, "F" => 5000, "G" => 6000, "H" => 8000) # ug/mL
prot = Dict("01" => 5/100 * 40, "02" => 5/100 * 20, "03" => 5/100 * 10, "04" => 5/100 * 5, "05" => 5/100 * 40, "06" => 5/100 * 20, "07" => 5/100 * 10, "08" => 5/100 * 5) # ng/uL
@rtransform!(df, :Substrate = conc[string(first(:Well))], :Enzyme = prot[:Well[2:end]], :Species = :Well[2:end] in ["01","02","03","04"] ? "VN" : "EC")
@rtransform!(
    df, 
    :Time = 60 * :Time, # s 
    :NADH = :Absorbance / extinction_coefficient * 100e-6  * 1000, # umol
    :Substrate = :Substrate / pga_mm * 1000, # uM
    :Enzyme = :Species == "VN" ? :Enzyme / vn_eno_mm : :Enzyme / ec_eno_mm, # mM
)
@rsubset!(df, :Time <= 20*60) # focus on linear part

df = @by df [:Species, :Enzyme, :Substrate, :Well] @astable begin
    prob = CurveFitProblem(:Time, :NADH)
    sol = solve(prob, LinearCurveFitAlgorithm())
    :V0 = sol.u[1] # umol/s this is the slope
end
@rtransform!(
    df,     
    :Column = :Well[2:end], # to make matching easier
    :Row = string(:Well[1]),
)

blanks = @rsubset(df, :Substrate == 0)
@rename!(blanks, :BlankSlope = :V0)
@select!(blanks, Not(:Well, :Row, :Enzyme, :Substrate, :Species))
df = @rsubset!(df, :Substrate != 0)
df = innerjoin(df, blanks, on = :Column)
@rtransform!(df, :V0corrected = :V0 - :BlankSlope)

# kinetics
u0 = [10.0, 100.0] # initial guesses
fn(a, x) = a[1] .* x ./ (a[2] .+ x) # Michaelis Menten function

kdf = @by df [:Enzyme, :Species] @astable begin
    prob = NonlinearCurveFitProblem(fn, [1.0, 10.0], :Substrate, :V0corrected)
    sol = solve(prob)
    :Vmax = sol.u[1] # umol/s 
    :kM = sol.u[2] # uM
end

@rtransform!(
    kdf, 
    :kcat = :Vmax / (:Enzyme * 100e-6 * 1000), # 1/s
)

# filter out bad replicates (concentration too low to measure accurately), easiest to just pick the bad values here since I don't label then earlier...
@rsubset!(kdf, !(:Species == "VN" && :kcat > 1000))
@rsubset!(kdf, !(:kM < 0))
@rsubset!(kdf, !(:Species == "EC" && :kcat < 1))

@by kdf :Species begin
    :Kcat = mean(:kcat)
    :Err = std(:kcat)
end
