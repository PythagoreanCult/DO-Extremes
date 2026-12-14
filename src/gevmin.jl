
using Distributions, Extremes



"""
    probmin(data::AbstractVector,z::Real) -> probability::Real
This function returns the probability an event being smaller than the Real z through the GEV
fit for the minima that comes from the data series stored in argument data.
"""
function probmin(data::AbstractVector,z::Real)
    minfit = gevfit(-data)
    minmodel = GeneralizedExtremeValue(location(minfit)[1],scale(minfit)[1],shape(minfit)[1])
    return 1 - cdf(minmodel,-z)
end



"""
    gevminfit(data::AbstractVector)
This function returns the GEV for the minima stored in argument data.
"""
function gevminfit(data::AbstractVector)
    minfit = gevfit(-data)
    return minfit
end




"""
    probmin(minfit::MaximumLikelihoodAbstractExtremeValueModel,z::Real) -> probability::Real
This function returns the probability an event being smaller than the Real z through the model minfit.
"""
function probmin(minfit::MaximumLikelihoodAbstractExtremeValueModel,z::Real) 
    loc,sca,sha = whatisnonstationary(minfit)
    if loc || sca || sha
        parametersintime = params(minfit)
        time = length(parametersintime)
        probs  = zeros(time)
        for i in 1:time
            minmodel = GeneralizedExtremeValue(parametersintime[i][1],parametersintime[i][2],parametersintime[i][3])
            probs[i] = 1 - cdf(minmodel,-z)
        end
        return probs
    else 
        minmodel = GeneralizedExtremeValue(location(minfit)[1],scale(minfit)[1],shape(minfit)[1])
        return 1 - cdf(minmodel,-z)
    end
end




"""
    returntimemin(minmodel::MaximumLikelihoodAbstractExtremeValueModel,z::Real) -> return_time::Real
This function returns the return time asociated of the level z through the model minmodel.
"""
function returntimemin(minmodel::MaximumLikelihoodAbstractExtremeValueModel,z::Real)
    1 ./ probmin(minmodel,z)
end


#=
function returnlevelmin(minmodel::GeneralizedExtremeValue,returntime::Real)
    #=μ,σ,ξ = location(minmodel)[1], scale(minmodel)[1], shape(minmodel)[1]
    return -(σ/ξ*(-1 -(-log(1/returntime)).^(-ξ)) + μ)=#
    -quantile(minmodel,1-1/returntime)
end
"""This WORKS!!"""
=#

"""
    returnlevelmin(minmodel::MaximumLikelihoodAbstractExtremeValueModel,returntime::Real) -> return_level::Real
This function returns the return level asociated of the time returntime through the model minmodel.
"""
function returnlevelmin(minmodel::GeneralizedExtremeValue,returntime::Real)
    return -quantile(minmodel,1-1/returntime)
end

"""
    returnlevelmin(minmodel::MaximumLikelihoodAbstractExtremeValueModel,returntime::Real) -> return_level::Real
This function returns the return level asociated of the time returntime through the model minmodel.
"""
function returnlevelmin(minfit::MaximumLikelihoodAbstractExtremeValueModel,returntime::Real)
    loc,sca,sha = whatisnonstationary(minfit)
    if loc || sca || sha
        parametersintime = params(minfit)
        time = length(parametersintime)
        levels  = zeros(time)
        for i in 1:time
            minmodel = GeneralizedExtremeValue(parametersintime[i][1],parametersintime[i][2],parametersintime[i][3])
            levels[i] = -quantile(minmodel,1-1/returntime)
        end
        return levels
    else 
        minmodel = GeneralizedExtremeValue(location(minfit)[1],scale(minfit)[1],shape(minfit)[1])
        return -quantile(minmodel,1-1/returntime)
    end
end



"""
    gevminfit(data::AbstractVector, covariate::AbstractVector, location::Bool, scale::Bool,shape::Bool) 
        ->  model::MaximumLikelihoodAbstractExtremeValueModel
This function computes the GEV fit of the minima held in the argument data, with the non-stationary parameters
that had asigned a true value (location, scale, shape). The non-stationary model is a linear function of the covariate
on the location and the shape, and the exponential of a linear function on the scale parameter to ensure positive
values. The fit is performed by maximum likelihood.
"""
function gevminfit(data::AbstractVector, covariate::AbstractVector, location::Bool, scale::Bool,shape::Bool)
    df = DataFrame(:mintemp => - data,:cov => covariate)
    if location
        if scale
            if shape
                model = gevfit(df,:mintemp, locationcovid = [:cov], shapecovid = [:cov], logscalecovid = [:cov])
            else
                model = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov])
            end
        else
            if shape
                model = gevfit(df,:mintemp, locationcovid = [:cov], shapecovid = [:cov])
            else
                model = gevfit(df,:mintemp, locationcovid = [:cov])
            end
        end

    else
        if scale
            if shape
                model = gevfit(df,:mintemp, shapecovid = [:cov], logscalecovid = [:cov])
            else
                model = gevfit(df,:mintemp, logscalecovid = [:cov])
            end
        else
            if shape
                model = gevfit(df,:mintemp, shapecovid = [:cov])
            else
                model = gevfit(df,:mintemp)
            end
        end
    end
    return model
end



"""
    cintmin(fittedmodel::MaximumLikelihoodAbstractExtremeValueModel, location::Bool, confidence::Real)
This function computes confidence intervals for the parameters of the model fittedmodel, with confidence
given by the argument confidence. It uses the covariance matrix to compute the parameters.
"""
function cintmin(fittedmodel::MaximumLikelihoodAbstractExtremeValueModel, location::Bool, confidence::Real)
    intervals = cint(fittedmodel,confidence)
    intervals[1] = -intervals[1]
    if location
        intervals[2] = -intervals[2]
    end
    return intervals
end