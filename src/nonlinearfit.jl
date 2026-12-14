"""
    mut(x,mu0,muL,muC,muR,muA,muW) -> float64
This function computes the value of the nonstationary location parameter μ 
as a function of the the stationary parameters and the covariate x.
"""
function mut(x,mu0,muL,muC,muR,muA,muW)
    mu0 + muL*x*sigmoid.((x-muC)/muW)+ muR*x*sigmoid.(-(x-muC)/muW)+ muA*sigmoid.((x-muC)/muW)
end

"""
    sigmat(x,sigma0,sigmaL,sigmaC,sigmaR,sigmaA,sigmaW) -> float64
This function computes the value of the nonstationary scale parameter σ
as a function of the the stationary parameters and the covariate x.
"""
function sigmat(x,sigma0,sigmaL,sigmaC,sigmaR,sigmaA,sigmaW)
    sigma0 + sigmaL*x*sigmoid((x-sigmaC)/sigmaW)+ sigmaR*x*sigmoid(-(x-sigmaC)/sigmaW)+ sigmaA*exp(-(x-sigmaC)^2/sigmaW)
end

"""
    xit(x,xi0,xiL,xiC,xiR,xiA,xiW) -> float64
This function computes the value of the nonstationary tail parameter ξ 
as a function of the the stationary parameters and the covariate x.
"""
function xit(x,xi0,xiL,xiC,xiR,xiA,xiW)
    xi0 + xiL*x*sigmoid((x-xiC)/xiW)+ xiR*x*sigmoid(-(x-xiC)/xiW)+ xiA*sin((x-xiC)/xiW)/exp(((x-xiC)/xiW)^2)
end


"""
    sigmoid(x) -> float64
This function computes the value of the sigmoid of the argument x.
"""
function sigmoid(x)
    1/(1+exp(-x))
end





"""
    getlonlat(i,j) -> [longitude,latitude]
This function converts the spatial indexes of the .nc files into longitude and latitude pairs.
"""
function getlonlat(i,j)
    long = vcat(range(0,356.25/2,48),range(-180,-3.75,48))
    lat = range(-87.16,87.16,48)
    return [long[i],lat[j]]
end



"""
    get_amoc_parameters(amocdata,tempdata,window) -> amocx,mus,sigmas,xis,lag
This function computes the parameters of a GEV distribution over a sliding window.
The temperature data are ordered according to their associated AMOC strength 
(lag corrected between -200 to 200 years), then a sliding window of width window is used
to select the data points over which a GEV fit is performed.
"""
function get_amoc_parameters(amocdata,tempdata,window)
    
    lags = -200:200
    ccor = crosscor(amocdata,tempdata,lags)
    corrmax = findmax(ccor)
    if corrmax[1]<0
        lagindex = findmin(ccor)[2]
    else
        lagindex = corrmax[2]
    end
    lag = lags[lagindex]

    if lag < 0
        sortmin = sortslices(hcat(amocdata[1-lag:end],tempdata[1:lag+end]),dims = 1)
    elseif lag > 0
        sortmin = sortslices(hcat(amocdata[1:end-lag],tempdata[lag+1:end]),dims = 1)
    else
        sortmin = sortslices(hcat(amocdata,tempdata),dims = 1)
    end
    mus = zeros(length(amocdata)-abs(lag)-window,3)
    sigmas = zeros(length(amocdata)-abs(lag)-window,3)
    xis = zeros(length(amocdata)-abs(lag)-window,3)
    amocx = zeros(length(amocdata)-abs(lag)-window)

    for i in 1:length(amocdata)-lag-window
        try
            fit = gevminfit(sortmin[i:i+window,2])
            intervals  = cintmin(fit,false,0.99)
            amocx[i] = mean(sortmin[i:i+window,1])
            mus[i,1] = - location(fit)[1]
            mus[i,2] = intervals[1][1]
            mus[i,3] = intervals[1][2]
            sigmas[i,1] = scale(fit)[1]
            sigmas[i,2] = exp(intervals[2][1])
            sigmas[i,3] = exp(intervals[2][2])
            xis[i,1] = shape(fit)[1]
            xis[i,2] = intervals[3][1]
            xis[i,3] = intervals[3][2]
            
        catch
            continue
        end

    end

    return amocx,mus,sigmas,xis,lag
end


"""
    get_amoc_parameters(amocdata,tempdata,window) -> amocx,mus,sigmas,xis,lag
This function computes the parameters of a GEV distribution over a sliding window.
The temperature data are ordered according to their associated AMOC strength 
(lag corrected by argument lag), then a sliding window of width window is used
to select the data points over which a GEV fit is performed.
"""
function get_amoc_parameters(amocdata,tempdata,window,lag)
    
    if lag < 0
        sortmin = sortslices(hcat(amocdata[1-lag:end],tempdata[1:lag+end]),dims = 1)
    elseif lag > 0
        sortmin = sortslices(hcat(amocdata[1:end-lag],tempdata[lag+1:end]),dims = 1)
    else
        sortmin = sortslices(hcat(amocdata,tempdata),dims = 1)
    end
    mus = zeros(length(amocdata)-abs(lag)-window,3)
    sigmas = zeros(length(amocdata)-abs(lag)-window,3)
    xis = zeros(length(amocdata)-abs(lag)-window,3)
    amocx = zeros(length(amocdata)-abs(lag)-window)

    for i in 1:length(amocdata)-lag-window
        try
            fit = gevminfit(sortmin[i:i+window,2])
            intervals  = cintmin(fit,false,0.99)
            amocx[i] = mean(sortmin[i:i+window,1])
            mus[i,1] = - location(fit)[1]
            mus[i,2] = intervals[1][1]
            mus[i,3] = intervals[1][2]
            sigmas[i,1] = scale(fit)[1]
            sigmas[i,2] = exp(intervals[2][1])
            sigmas[i,3] = exp(intervals[2][2])
            xis[i,1] = shape(fit)[1]
            xis[i,2] = intervals[3][1]
            xis[i,3] = intervals[3][2]
            
        catch
            continue
        end

    end

    return amocx,mus,sigmas,xis,lag
end


#=
function tipping_model(x,point)
    tip0,tipL,tipC,tipR,tipA,tipW = point
    tip0 .+ tipL*x .*sigmoid.((x .-tipC)/tipW)+ tipR*x .*sigmoid.(-(x .-tipC)/tipW) + tipA*sigmoid.((x .-tipC)/tipW)
end


function fit_to_tipping_model(amocx,tippingdata)
    
    objfunc(point,p) = sum((tipping_model(amocx,point) - tippingdata).^2)
    amplitude = tippingdata[end]-tippingdata[1]
    if amplitude >0
        tipping0 = minimum(tippingdata)
    else
        tipping0 = maximum(tippingdata)
    end
    x0 = [tipping0,0.0,mean(amocx),0.0, amplitude ,1.0]
    p = []
    prob = Optimization.OptimizationProblem(objfunc, x0, p)
    sol = solve(prob, Optim.NelderMead())
    #score = objfunc(sol,p)
    return sol
end


function fit_to_tipping_model(amocx,tippingdata, parameter_guess)
    
    objfunc(point,p) = sum((tipping_model(amocx,point) - tippingdata).^2)
    x0 = parameter_guess
    p = []
    prob = Optimization.OptimizationProblem(objfunc, x0, p)
    sol = solve(prob, Optim.NelderMead())
    #score = objfunc(sol,p)
    return sol
end

function fit_to_line(amocx,tippingdata)
    
    objfunc(point,p) = sum(((amocx * point[2] .+ point[1]) - tippingdata).^2)
    x0 = [minimum(tippingdata), (maximum(tippingdata)-minimum(tippingdata))/(maximum(amocx)-minimum(amocx))]
    p = []
    prob = Optimization.OptimizationProblem(objfunc, x0, p)
    sol = solve(prob, Optim.NelderMead())
    #score = objfunc(sol,p)
    return sol
end


function laplace_seesaw(temp, τ, seesaw0)

    temp = temp .- mean(temp)
    len = length(temp)
    seesaw = zeros(len)
    int = zeros(1)
    for i in 1:len
        int =  temp[i:-1:1] .* exp.(-(1:i)/τ) 
        seesaw[i] = - sum(int)/τ + seesaw0
        println(i/len*100,"%")
    end
    return seesaw
end

function rolling_average(data,window)
    len = length(data)
    newlen = len-window+1
    average = zeros(newlen)
    for i in 1:newlen
        average[i] = mean(data[i:i+window-1])
    end
    return average
end

function rolling_variance(data,window)
    len = length(data)
    newlen = len-window+1
    variance = zeros(newlen)
    for i in 1:newlen
        variance[i] = var(data[i:i+window-1])
    end
    return variance
end



function rolling_autocor(data,window)
    len = length(data)
    newlen = len-window+1
    autocor = zeros(newlen)
    for i in 1:newlen-1
        autocor[i] = cor(data[i:i+window-1],data[i+1:i+window])
    end
    return autocor
end

function normalize_data(data)
    centred_data = data .-mean(data)
    extremes = extrema(centred_data)
    return centred_data/(extremes[2]-extremes[1])
end

=#

"""
    get_states_partition(amoc, downthres, upthres) -> stadtointer,intertostad
This function computes an algorithmic division of the data series of the amoc into an 
ON and an OFF state. The arguments downthres and upthres regulate which points fall in
which states. Points belong to the ON state after the first time that the upthres is 
crossed after one or more crossings of the downthres and viceversa.
"""
function get_states_partition(amoc, downthres, upthres)
    len = length(amoc)
    iterate = 2
    stadial = false
    interstadial = false
    noskip = true
    stadtointer = []
    intertostad = []
    transittimes = []
    if amoc[1]>upthres
        interstadial = true
    elseif amoc[1]< downthres
        stadial = true
    end

    while iterate < len
        while stadial
            if amoc[iterate] < downthres
                transittimes = []
            elseif amoc[iterate] < upthres
                push!(transittimes,iterate)
            elseif amoc[iterate] >= upthres
                interstadial = true
                stadial = false
            end
            if iterate < len
                iterate += 1
            else 
                noskip = false
                break
            end
        end
        if noskip
            push!(stadtointer,extrema(transittimes))
        end
        while interstadial
            if amoc[iterate] > upthres
                transittimes = []
            elseif amoc[iterate] > downthres
                push!(transittimes,iterate)
            elseif amoc[iterate] <= downthres
                interstadial = false
                stadial = true
            end
            if iterate < len
                iterate += 1
            else 
                noskip = false
                break
            end
        end
        if noskip
            push!(intertostad,extrema(transittimes))
        end
    end
    return stadtointer,intertostad
end



"""
    divide_series(amocdata, tempdata, lag, downthres, upthres) -> amoccut, tempcut
This function returns an algorithmic division of a temperature data series lag corrected
accordingto the division algorithm (see get_states_partition above) of the amoc into an 
ON and an OFF state. The arguments downthres and upthres regulate which points fall in
which states. Points belong to the ON state after the first time that the upthres is 
crossed after one or more crossings of the downthres and viceversa.
"""
function divide_series(amocdata, tempdata, lag, downthres, upthres)
    stadial_to_inter,inter_to_stadial = get_states_partition(amoc, downthres, upthres)
    even = length(stadial_to_inter) == length(inter_to_stadial)
    
    amoccut = vcat(amocdata[1:stadial_to_inter[1][1]-1],amocdata[stadial_to_inter[1][2]+1:inter_to_stadial[1][1]-1])
    tempcut = vcat(tempdata[1:stadial_to_inter[1][1]-1+lag],tempdata[stadial_to_inter[1][2]+1+lag:inter_to_stadial[1][1]-1+lag])


    for i in 1:length(inter_to_stadial)-1
        amoccut = vcat(amoccut,amocdata[inter_to_stadial[i][2]:stadial_to_inter[i+1][1]-1])
        amoccut = vcat(amoccut, amocdata[stadial_to_inter[i+1][2]+1:inter_to_stadial[i+1][1]-1])
        tempcut = vcat(tempcut,tempdata[inter_to_stadial[i][2]+lag:stadial_to_inter[i+1][1]-1+lag])
        tempcut = vcat(tempcut,tempdata[stadial_to_inter[i+1][2]+1+lag:inter_to_stadial[i+1][1]-1+lag])
    end
    if even
        amoccut = vcat(amoccut,amocdata[inter_to_stadial[end][2]+1:end])
        tempcut = vcat(tempcut, tempdata[inter_to_stadial[end][2]+1+lag:end])
    end
    return amoccut,tempcut
end