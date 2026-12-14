
using Distributions, Extremes, Optimization, OptimizationOptimJL


"""
    amocice(amoc) -> amoc_data_series    
Produces the AMOC strength data series from the MOC file. The AMOC strength is
is defined as the maximum of the annual average of the sum of the flow in the 
three components, between 20 and 50 degrees north and between 
500 and 2000 meters depth.
"""
function amocice(amoc)

    tentativeamoc2 = amoc[70:81,34:46,1,:] + amoc[70:81,34:46,2,:] + amoc[70:81,34:46,3,:] 
    sizeamoc = size(tentativeamoc2)

    tentative_annual_amoc = zeros(sizeamoc[1],sizeamoc[2], round(Int64,sizeamoc[3]/12))
    for i in 1: round(Int64,sizeamoc[3]/12)
        tentative_annual_amoc[:,:,i] = mean(tentativeamoc2[:,:,(i-1)*12+1:(i-1)*12+12], dims=3)
    end
    return [maximum(tentative_annual_amoc[:,:,i]) for i in 1: round(Int64,sizeamoc[3]/12)]
end

#=
function amocice_annual(amoc)

    tentativeamoc2 = amoc[70:81,34:46,1,:] + amoc[70:81,34:46,2,:] + amoc[70:81,34:46,3,:] 
    sizeamoc = size(tentativeamoc2)

    return [maximum(tentativeamoc2[:,:,i]) for i in 1: sizeamoc[3]]
end



function expfitamoc(amoc,init)
    time = 1:length(amoc)
    objfunc(point,p) = sum((amoc .- fittingODE(amoc,point,p)).^2)
    x0 = [amoc[end],10]
    p = [init]
    prob = Optimization.OptimizationProblem(objfunc, x0, p)
    sol = solve(prob, Optim.NelderMead())
    score = objfunc(sol,p)
    return sol, score
end

function scorebreakingpoints(amoc,breakingpoints)
    npoints = length(breakingpoints)
    sol, minscore = expfitamoc(amoc[1:breakingpoints[1]],amoc[1])
    endpoint = fittingODE(amoc[1:breakingpoints[1]],sol,amoc[1])[end]
    for i in 1:npoints-1
        sol,score = expfitamoc(amoc[breakingpoints[i]:breakingpoints[i+1]],endpoint)
        minscore += score
        endpoint = fittingODE(amoc[breakingpoints[i]:breakingpoints[i+1]],sol,endpoint)[end]
    end
    sol,score = expfitamoc(amoc[breakingpoints[end]:end],endpoint)
    minscore += score
end 
    
function fitbreakingpointsamoc(amoc,breakingpoints,variationrange)
    variation = floor(Int64,variationrange/2)
    npoints = length(breakingpoints)
    minscore = scorebreakingpoints(amoc,breakingpoints)  
    oldpoint = breakingpoints[1]
    for i in -variation:variation
        newpoint = oldpoint + i
        newbreaking = vcat([newpoint],breakingpoints[2:npoints])
        newscore = scorebreakingpoints(amoc,newbreaking)
        if newscore < minscore
            breakingpoints = newbreaking
            minscore = newscore
        end
    end
    for j in 1:npoints-2
        oldpoint = breakingpoints[j+1]
        for i in -variation:variation
            newpoint = oldpoint + i
            newbreaking = vcat(breakingpoints[1:j],[newpoint],breakingpoints[j+2:npoints])
            newscore = scorebreakingpoints(amoc,newbreaking)
            if newscore < minscore
                breakingpoints = newbreaking
                minscore = newscore
            end
        end
    end
    oldpoint = breakingpoints[end]
    for i in -variation:variation
        newpoint = oldpoint + i
        newbreaking = vcat(breakingpoints[1:npoints-1],[newpoint])
        newscore = scorebreakingpoints(amoc,newbreaking)
        if newscore < minscore
            breakingpoints = newbreaking
            minscore = newscore
        end
    end
    return breakingpoints
end


function fittingODEstep(x,dt,x1,tau1)
    dx = -(x-x1)/tau1*dt
    return x + dx
end

function fittingODE(amoc,point,p)
    time = length(amoc)
    dt = 0.1
    distime = trunc(Int64,time/dt)
    x = p[1]
    tr = ones(distime)*x
    for i in 2:distime
        tr[i] = fittingODEstep(x,dt,point[1],point[2])
        x = tr[i]
    end
    return tr[1:10:end]
end

=#