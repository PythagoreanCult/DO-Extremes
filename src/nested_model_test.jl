# Tests for 
using Distributions, Extremes


"""
    modelhypothesistest(simplemodel::MaximumLikelihoodAbstractExtremeValueModel,
        complexmodel::MaximumLikelihoodAbstractExtremeValueModel,significance::Real) -> reject::Bool
This function performs a likelihood ratio test between two nested models at significance level 
significance. It returns a boolean called reject that determines if the simple model is rejected at
the significance level.
"""
function modelhypothesistest(simplemodel::MaximumLikelihoodAbstractExtremeValueModel,complexmodel::MaximumLikelihoodAbstractExtremeValueModel,significance::Real)
    statistic = 2.0 *(Extremes.loglike(complexmodel) - Extremes.loglike(simplemodel))
    if statistic < 0
        if abs(statistic) < 0.05
            statistic = abs(statistic)
        else
            #error("Put the more complex model as second argument, not first. If the order is correct, the maximum likelihood algorithm caused the function to crash.")
            return false
        end
    end
    degreesoffreedom = abs(Extremes.nparameter(simplemodel.model)-Extremes.nparameter(complexmodel.model))
    chisqdist = Chisq(degreesoffreedom)
    testvalue = quantile(chisqdist, 1.0 - significance)
        if testvalue < statistic
            #chosenmodel = complexmodel
            println("Complex model is preferred at significance ", (1-significance)*100," %")
            reject = true
        else
            #chosenmodel = simplemodel
             println("Simple model is preferred at significance ", (1-significance)*100," %")
            reject = false
        end
    return reject#, chosenmodel
end



#=
function fullpairwisegevtest(data, covariate, significance::Real)
    
    df = DataFrame(:mintemp => data,:cov => covariate)
    simplemodel = gevfit(df,:mintemp)
    complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov])
    complexmodel2 = gevfit(df,:mintemp, logscalecovid = [:cov])
    complexmodel3 = gevfit(df,:mintemp, shapecovid = [:cov])
    reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
    #reject1, scale, shape = isnonstationaritysignificant(complexmodel1,reject1,false,false, significance)
    #println(reject1)
    reject2 = modelhypothesistest(simplemodel,complexmodel2,significance)
    #location, reject2, shape = isnonstationaritysignificant(complexmodel2,false,reject2,false, significance)
    reject3 = modelhypothesistest(simplemodel,complexmodel3,significance)
    #location, scale, reject3 = isnonstationaritysignificant(complexmodel3,false,false,reject3, significance)

    if !(reject1||reject2||reject3)
        complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov])
        complexmodel2 = gevfit(df,:mintemp, locationcovid = [:cov], shapecovid = [:cov])
        complexmodel3 = gevfit(df,:mintemp, logscalecovid = [:cov], shapecovid = [:cov])
        reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
        #location, scale, shape = isnonstationaritysignificant(complexmodel1,true,true,false, significance)
        #reject1 = location & scale & reject1
        reject2 = modelhypothesistest(simplemodel,complexmodel2,significance)
        #location, scale, shape = isnonstationaritysignificant(complexmodel2,true,false,true, significance)
        #reject2 = location & scale & reject2
        reject3 = modelhypothesistest(simplemodel,complexmodel3,significance)
        #location, scale, shape = isnonstationaritysignificant(complexmodel3,false,true,true, significance)
        #reject3 = location & scale & reject3

        if !(reject1||reject2||reject3)
            complexmodel1 = gevfit(df, :mintemp, locationcovid = [:cov], logscalecovid = [:cov], shapecovid = [:cov])
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
            #location, scale, shape = isnonstationaritysignificant(complexmodel1,true,true,true, significance)
            #reject1 = location & scale & shape & reject1

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Stationary model works best at significance ", (1-significance)*100," %")
                return simplemodel
            end

        elseif reject1
            simplemodel = complexmodel1
            complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov], shapecovid = [:cov])
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
            #location, scale, shape = isnonstationaritysignificant(complexmodel1,true,true,true, significance)
            #reject1 = shape & reject1

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel
            else
                println("Location and Scale vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end
            
        elseif reject2
            simplemodel = complexmodel2
            complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov], shapecovid = [:cov])
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
            #location, scale, shape = isnonstationaritysignificant(complexmodel1,true,true,true, significance)
            #reject1 = scale & reject1

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Location and Shape vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        else
            simplemodel = complexmodel3
            complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov], shapecovid = [:cov])
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
            #location, scale, shape = isnonstationaritysignificant(complexmodel1,true,true,true, significance)
            #reject1 = location & reject1

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        end
    elseif reject1

        simplemodel = complexmodel1
        complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov])
        complexmodel2 = gevfit(df,:mintemp, locationcovid = [:cov], shapecovid = [:cov])
        reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
        #location, reject1, shape = isnonstationaritysignificant(complexmodel1,true,reject1,false, significance)
        reject2 = modelhypothesistest(simplemodel,complexmodel2,significance)
        #location, scale, reject2 = isnonstationaritysignificant(complexmodel2,true,false,reject2, significance)

        if !(reject1||reject2)
            complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov], shapecovid = [:cov])
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
            #location, scale, shape = isnonstationaritysignificant(complexmodel1,true,true,true, significance)
            #reject1 = scale & shape & reject1

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Location varies in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        elseif reject1 
            simplemodel = complexmodel1
            complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov], shapecovid = [:cov])
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
            #location, scale, reject1 = isnonstationaritysignificant(complexmodel1,true,true,reject1, significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Location and Scale vary at significance ", (1-significance)*100," %")
                return simplemodel
            end

        else
            simplemodel = complexmodel2
            complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov], shapecovid = [:cov])
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
            #location, reject1, shape = isnonstationaritysignificant(complexmodel1,true,reject1,true, significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        end

    elseif reject2
        simplemodel = complexmodel2
        complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov])
        complexmodel2 = gevfit(df,:mintemp, logscalecovid = [:cov], shapecovid = [:cov])
        reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
        #reject1, scale, shape = isnonstationaritysignificant(complexmodel1,reject1,true,false, significance)
        reject2 = modelhypothesistest(simplemodel,complexmodel2,significance)
        #location, scale, reject2 = isnonstationaritysignificant(complexmodel2,false,true,reject2, significance)

        if !(reject1 || reject2)
            complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov], shapecovid = [:cov])
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
            #location, scale, shape = isnonstationaritysignificant(complexmodel1,true,true,true, significance)
            #reject1 = location & shape & reject1

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Scale varies in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        elseif reject1 
            simplemodel = complexmodel1
            complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov], shapecovid = [:cov])
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
            #location, scale, reject1 = isnonstationaritysignificant(complexmodel1,true,true,reject1, significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Location and Scale vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        else
            simplemodel = complexmodel2
            complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov], shapecovid = [:cov])
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
           # reject1, reject1, shape = isnonstationaritysignificant(complexmodel1,reject1,true,true, significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        end
    else
        simplemodel = complexmodel3
        complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], shapecovid = [:cov])
        complexmodel2 = gevfit(df,:mintemp, logscalecovid = [:cov], shapecovid = [:cov])
        reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
        #reject1, scale, shape = isnonstationaritysignificant(complexmodel1,reject1,false,true, significance)
        reject2 = modelhypothesistest(simplemodel,complexmodel2,significance)
        #location, reject2, shape = isnonstationaritysignificant(complexmodel2,false,reject2,true, significance)

        if !(reject1||reject2)
            complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov], shapecovid = [:cov])
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
            #location, scale, shape = isnonstationaritysignificant(complexmodel1,true,true,true, significance)
            #reject1 = location & scale & reject1

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Shape varies on time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        elseif reject1 
            simplemodel = complexmodel1
            complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov], shapecovid = [:cov])
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
            #location, reject1, shape = isnonstationaritysignificant(complexmodel1,true,reject1,true, significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Location and shape vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        else
            simplemodel = complexmodel2
            complexmodel1 = gevfit(df,:mintemp, locationcovid = [:cov], logscalecovid = [:cov], shapecovid = [:cov])
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
            #reject1, scale, shape = isnonstationaritysignificant(complexmodel1,reject1,true,true, significance)

            if reject1
                println("Location Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end
            
        end        
    end      
end

=#

"""
    isgevnonstationaritysignificant(model::MaximumLikelihoodAbstractExtremeValueModel,location::Bool,
        scale::Bool,shape::Bool,significance::Real) -> location::Bool, scale::Bool, shape::Bool
This function performs a secondary test to assess the significance of the non-stationarity in one parameter.
This test is not an statistical test, it only computes confidence intervals at a given significance and checks
whether zero lies within the confidence interval of a parameter that makes the model nonstationary. If so, it 
updates the boolean values location, scale and shape, where true means that the parameter is nonstationarity
and false that it is not.
"""
function isgevnonstationaritysignificant(model::MaximumLikelihoodAbstractExtremeValueModel,location::Bool,scale::Bool,shape::Bool,significance::Real)
    intervals = cint(model,1 - significance)
    #println(intervals)
    if location
        if scale
            if shape
                #intervals = cint(model,significance)
                ext = extrema(intervals[2])
                if ext[1]<0<ext[2]
                    location = false
                end
                ext = extrema(intervals[4])
                if ext[1]<0<ext[2]
                    scale = false
                end                
                ext = extrema(intervals[6])
                if ext[1]<0<ext[2]
                    shape = false
                end
            else
                #intervals = cint(model,significance)
                ext = extrema(intervals[2])
                if ext[1]<0<ext[2]
                    location = false
                end
                ext = extrema(intervals[4])
                if ext[1]<0<ext[2] 
                    scale = false
                end
            end
        else
            if shape
                #intervals = cint(model,significance)
                ext = extrema(intervals[2])
                if ext[1]<0<ext[2]
                    location = false
                end
                ext = extrema(intervals[5])
                if ext[1]<0<ext[2] 
                    shape = false
                end               
            else
                #intervals = cint(model,significance)
                ext = extrema(intervals[2])
                println(ext)
                if ext[1]<0<ext[2]
                    location = false
                end
            end
        end
    else
        if scale
            if shape
                #intervals = cint(model,significance)
                ext = extrema(intervals[3])
                if ext[1]<0<ext[2] 
                    scale = false
                end                
                ext = extrema(intervals[5])
                if ext[1]<0<ext[2]
                    shape = false
                end
            else
                #intervals = cint(model,significance)
                ext = extrema(intervals[3])
                if ext[1]<0<ext[2]
                    scale = false
                end                
            end
        else
            if shape
                #intervals = cint(model,significance)             
                ext = extrema(intervals[4])
                if ext[1]<0<ext[2]
                    shape = false
                end
            end
        end
    end
    return location,scale,shape
end


"""
    isgevnonstationaritysignificant(model::MaximumLikelihoodAbstractExtremeValueModel,significance::Real))
         -> model::MaximumLikelihoodAbstractExtremeValueModel
This function performs a secondary test to assess the significance of the non-stationarity in the parameter 
of the model. This test is not an statistical test, it only computes confidence intervals at a given significance 
and checks whether zero lies within the confidence interval of a parameter that makes the model nonstationary.
If so, it updates the model.
"""
function isgevnonstationaritysignificant(model::MaximumLikelihoodAbstractExtremeValueModel,significance::Real)
    location1,scale1,shape1 = whatisnonstationary(model)
    if !(location1 || scale1 || shape1)
        println("Model is already stationary")
        return model 
    else
        location2, scale2, shape2 = isgevnonstationaritysignificant(model,location1,scale1,shape1,significance)
        if (location1==location2)&(scale1==scale2)&(shape1==shape2)
            println("All nonstationarity is significant at ", (1 - significance)*100," %")
            return model
        else
            if location1
                covariate = model.model.location.covariate[1].value
            elseif scale1
                covariate = model.model.logscale.covariate[1].value
            else shape1
                covariate = model.model.shape.covariate[1].value
            end
            data = model.model.data.value
            df = DataFrame(:data => data,:cov => covariate)
            if location2 & scale2 & !shape2
                model = gevfit(df,:data, locationcovid = [:cov], logscalecovid = [:cov])
            elseif location2 & !scale2 & shape2
                model = gevfit(df,:data, locationcovid = [:cov], shapecovid = [:cov])
            elseif !location2 & scale2 & shape2
                model = gevfit(df,:data, logscalecovid = [:cov], shapecovid = [:cov])
            elseif location2 & !scale2 & !shape2
                model = gevfit(df,:data, locationcovid = [:cov])
            elseif !location2 & scale2 & !shape2
                model = gevfit(df,:data, logscalecovid = [:cov])
            elseif !location2 & !scale2 & shape2
                model = gevfit(df,:data, shapecovid = [:cov])
            else
                model = gevfit(df,:data)
            end
            return model
        end
    end
end









"""
    whatisnonstationary(model::MaximumLikelihoodAbstractExtremeValueModel) -> location::Bool, scale::Bool, shape::Bool
Auxiliary function that returns boolean values which indicate whether a parameter of a model is nonstationary
in the order location, scale, shape. True means that the model is non-stationary in that parameter.
"""
function whatisnonstationary(model::MaximumLikelihoodAbstractExtremeValueModel)
    if length(model.model.location.covariate) == 1
        location = true
    else 
        location = false
    end
    if length(model.model.logscale.covariate) == 1
        scale = true
    else 
        scale = false
    end
        if length(model.model.shape.covariate) == 1
        shape = true
    else 
        shape = false
    end
    return location, scale, shape
end






"""
    fullpairwisegevmintest(data, covariate, significance::Real) -> model::MaximumLikelihoodAbstractExtremeValueModel
These function computes all possible 8 models (the combinations of stationarity and non-stationarity in the different
parameters), and performs all possible tests between nested models. In case that several non-nested models are 
possible, the "simpler" ones take priority. Which one is simpler is decided by the following order: nonstationarity
in the location parameter is preferred to nonstationarity in the scale parameter, which is preferred to nonstationarity
in the shape parameter. The rest of the choices are performed by tests. This function returns the chosen model.
"""
function fullpairwisegevmintest(data, covariate, significance::Real)
    
    simplemodel = gevminfit(data,covariate, false, false, false)
    complexmodel1 = gevminfit(data, covariate, true, false, false)
    complexmodel2 = gevminfit(data, covariate, false, true, false)
    complexmodel3 = gevminfit(data, covariate, false, false, true)
    reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
    reject2 = modelhypothesistest(simplemodel,complexmodel2,significance)
    reject3 = modelhypothesistest(simplemodel,complexmodel3,significance)

    if !(reject1||reject2||reject3)
        complexmodel1 = gevminfit(data, covariate, true, true, false)
        complexmodel2 = gevminfit(data, covariate, true, false, true)
        complexmodel3 = gevminfit(data, covariate, false, true, true)
        reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
        reject2 = modelhypothesistest(simplemodel,complexmodel2,significance)
        reject3 = modelhypothesistest(simplemodel,complexmodel3,significance)

        if !(reject1||reject2||reject3)
            complexmodel1 = gevminfit(data, covariate, true, true, true)
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Stationary model works best at significance ", (1-significance)*100," %")
                return simplemodel
            end

        elseif reject1
            simplemodel = complexmodel1
            complexmodel1 = gevminfit(data, covariate, true, true, true)
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel
            else
                println("Location and Scale vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end
            
        elseif reject2
            simplemodel = complexmodel2
            complexmodel1 = gevminfit(data, covariate, true, true, true)
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
            #location, scale, shape = isnonstationaritysignificant(complexmodel1,true,true,true, significance)
            #reject1 = scale & reject1

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Location and Shape vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        else
            simplemodel = complexmodel3
            complexmodel1 = gevminfit(data, covariate, true, true, true)
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        end
    elseif reject1

        simplemodel = complexmodel1
        complexmodel1 = gevminfit(data, covariate, true, true, false)
        complexmodel2 = gevminfit(data, covariate, true, false, true)
        reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
        reject2 = modelhypothesistest(simplemodel,complexmodel2,significance)

        if !(reject1||reject2)
            complexmodel1 = gevminfit(data, covariate, true, true, true)
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Location varies in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        elseif reject1 
            simplemodel = complexmodel1
            complexmodel1 = gevminfit(data, covariate, true, true, true)
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Location and Scale vary at significance ", (1-significance)*100," %")
                return simplemodel
            end

        else
            simplemodel = complexmodel2
            complexmodel1 = gevminfit(data, covariate, true, true, true)
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        end

    elseif reject2
        simplemodel = complexmodel2
        complexmodel1 = gevminfit(data, covariate,true, true, false)
        complexmodel2 = gevminfit(data, covariate, false, true, true)
        reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
        reject2 = modelhypothesistest(simplemodel,complexmodel2,significance)

        if !(reject1 || reject2)
            complexmodel1 = gevminfit(data, covariate, true, true, true)
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Scale varies in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        elseif reject1 
            simplemodel = complexmodel1
            complexmodel1 = gevminfit(data, covariate, true, true, true)
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Location and Scale vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        else
            simplemodel = complexmodel2
            complexmodel1 = gevminfit(data, covariate, true, true, true)
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        end
    else
        simplemodel = complexmodel3
        complexmodel1 = gevminfit(data, covariate, true, false, true)
        complexmodel2 = gevminfit(data, covariate, false, true, true)
        reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)
        reject2 = modelhypothesistest(simplemodel,complexmodel2,significance)

        if !(reject1||reject2)
            complexmodel1 = gevminfit(data, covariate, true, true, true)
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Shape varies on time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        elseif reject1 
            simplemodel = complexmodel1
            complexmodel1 = gevminfit(data, covariate, true, true, true)
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)

            if reject1
                println("Location, Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Location and shape vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end

        else
            simplemodel = complexmodel2
            complexmodel1 = gevminfit(data, covariate, true, true, true)
            reject1 = modelhypothesistest(simplemodel,complexmodel1,significance)

            if reject1
                println("Location Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return complexmodel1
            else
                println("Scale and Shape vary in time at significance ", (1-significance)*100," %")
                return simplemodel
            end
            
        end        
    end      
end

#=
function carefultesting(data, covariate, significance::Real)

    simplemodel = gevminfit(data,covariate, false, false, false)
    if shape(simplemodel)[1]==0.0
        
    end
end

function simplestworkingmodel(data, covariate, location::Bool,scale::Bool,shape::Bool)
    if !(location||scale||shape)
        try
            model = gevminfit(data,covariate, false, false, false)
        catch
            model = simplestworkingmodel(data, covariate, true,false,false)
        end
        if shape(simplemodel)[1] == 0.0
            model = simplestworkingmodel(data, covariate, true,false,false)
        else
            return model
        end
    elseif location && !scale && !shape
        try
            model = gevminfit(data,covariate, true, false, false)
        catch
            model = simplestworkingmodel(data, covariate, false, true, false)
        end
        if shape(simplemodel)[1] == 0.0
            model = simplestworkingmodel(data, covariate, false, true, false)
        end







=#

"""
    allminmodels(data, covariate,significance) -> cube
Auxiliary function which computes all possible 8 models (the combinations of stationarity and non-stationarity in the different
parameters), to check which ones converge.
"""
function allminmodels(data, covariate,significance)
    cube = BitArray(undef,2,2,2)
    flag = true
    try
        model = gevminfit(data,covariate, false, false, false)
        if shape(model)[1] == 0.0 
            flag = false
        end
    catch
        flag = false
        #model = simplestworkingmodel(data, covariate, true,false,false)
    end
    if flag
        cube[1,1,1] = 1
    end
    

    flag = true
    try
        model = gevminfit(data,covariate, true, false, false)
        if shape(model)[1] == 0.0 
            flag = false
        end
        intervals = cintmin(model,true,1-significance)
        ext = extrema(intervals[2])
        if ext[1] < 0 < ext[2]
            flag = false
        end
    catch
        flag = false
    end
    if flag
        cube[2,1,1] = 1
    end
    
    flag = true
        try
        model = gevminfit(data,covariate, false, true, false)
        if shape(model)[1] == 0.0 
            flag = false
        end
        intervals = cintmin(model,false,1-significance)
        ext = extrema(intervals[3])
        if ext[1] < 0 < ext[2]
            flag = false
        end
    catch
        flag = false
        #model = simplestworkingmodel(data, covariate, true,false,false)
    end
    if flag
        cube[1,2,1] = 1
    end
    
    flag = true
    try
        model = gevminfit(data,covariate, false, false, true)
        if shape(model)[1] == 0.0 
            flag = false
        end
        intervals = cintmin(model,false,1-significance)
        ext = extrema(intervals[4])
        if ext[1] < 0 < ext[2]
            flag = false
        end
    catch
        flag = false
        #model = simplestworkingmodel(data, covariate, true,false,false)
    end
    if flag
        cube[1,1,2] = 1
    end
        
    flag = true
    try
        model = gevminfit(data,covariate, true, true, false)
        if shape(model)[1] == 0.0 
            flag = false
        end
        intervals = cintmin(model,true,1-significance)
        ext = extrema(intervals[2])
        if ext[1] < 0 < ext[2]
            flag = false
        end
        ext = extrema(intervals[4])
        if ext[1] < 0 < ext[2]
            flag = false
        end
    catch
        flag = false
        #model = simplestworkingmodel(data, covariate, true,false,false)
    end
    if flag
        cube[2,2,1] = 1
    end
        
    flag = true
    try
        model = gevminfit(data,covariate, true, false, true)
        if shape(model)[1] == 0.0 
            flag = false
        end
        intervals = cintmin(model,true,1-significance)
        ext = extrema(intervals[2])
        if ext[1] < 0 < ext[2]
            flag = false
        end
        ext = extrema(intervals[5])
        if ext[1] < 0 < ext[2]
            flag = false
        end
    catch
        flag = false
    end
    if flag
        cube[2,1,2] = 1
    end
        
    flag = true
    try
        model = gevminfit(data,covariate, false, true, true)
        if shape(model)[1] == 0.0 
            flag = false
        end
        intervals = cintmin(model,false,1-significance)
        ext = extrema(intervals[3])
        if ext[1] < 0 < ext[2]
            flag = false
        end
        ext = extrema(intervals[5])
        if ext[1] < 0 < ext[2]
            flag = false
        end
    catch
        flag = false
        #model = simplestworkingmodel(data, covariate, true,false,false)
    end
    if flag
        cube[1,2,2] = 1
    end
        
    
    flag = true
    try
        model = gevminfit(data,covariate, true, true, true)
        if shape(model)[1] == 0.0 
            flag = false
        end
        intervals = cintmin(model,true,1-significance)
        ext = extrema(intervals[2])
        if ext[1] < 0 < ext[2]
            flag = false
        end
        ext = extrema(intervals[4])
        if ext[1] < 0 < ext[2]
            flag = false
        end
        ext = extrema(intervals[6])
        if ext[1] < 0 < ext[2]
            flag = false
        end
    catch
        flag = false
        #model = simplestworkingmodel(data, covariate, true,false,false)
    end
    if flag
        cube[2,2,2] = 1
    end

    return cube
end


"""
    getbestminmodel(data::AbstractVector,cov::AbstractVector,significance::Real) -> model::MaximumLikelihoodAbstractExtremeValueModel
This function computes all possible 8 models (the combinations of stationarity and non-stationarity in the different
parameters), and performs all possible tests between nested models out of those that converge. In case that several non-nested models are 
possible, the "simpler" ones take priority. Which one is simpler is decided by the following order: nonstationarity
in the location parameter is preferred to nonstationarity in the scale parameter, which is preferred to nonstationarity
in the shape parameter. The rest of the choices are performed by tests. This function returns the chosen model.

"""
function getbestminmodel(data::AbstractVector,cov::AbstractVector,significance::Real)

    cube = allminmodels(data,cov, significance)
    if sum(cube) == 0
        return NaN
    elseif sum(cube) == 1
        if cube[1,1,1]
            chosenmodel = gevminfit(data,cov,false,false,false)
        elseif cube[2,1,1]
            chosenmodel = gevminfit(data,cov,true,false,false)
        elseif cube[1,2,1]
            chosenmodel = gevminfit(data,cov,false,true,false)
        elseif cube[1,1,2]
            chosenmodel = gevminfit(data,cov,false,false,true)
        elseif cube[2,2,1]
            chosenmodel = gevminfit(data,cov,true,true,false)
        elseif cube[2,1,2]
            chosenmodel = gevminfit(data,cov,true,false,true)
        elseif cube[1,2,2]
            chosenmodel = gevminfit(data,cov,false,true,true)
        else
            chosenmodel = gevminfit(data,cov, true,true,true)
        end
        return chosenmodel
    end

    if cube[1,1,1]
        simplemodel = gevminfit(data,cov,false,false,false)
        if cube[2,1,1]
            complexmodel = gevminfit(data,cov,true,false,false)
            reject = modelhypothesistest(simplemodel,complexmodel,significance)
            if reject
                chosenmodel = complexmodel
            else
                chosenmodel = simplemodel
            end
            if cube[2,2,1]
                complexmodel = gevminfit(data,cov,true,true,false)
                reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                if reject
                    chosenmodel = complexmodel
                end
                if cube[2,2,2]
                    complexmodel = gevminfit(data,cov,true,true,true)
                    reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                    if reject
                        return complexmodel
                    else
                        return chosenmodel
                    end
                else
                    return chosenmodel
                end
            else
                if cube[2,1,2]
                    complexmodel = gevminfit(data,cov,true,false,true)
                    reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                    if reject
                        chosenmodel = complexmodel
                    end
                    if cube[2,2,2]
                        complexmodel = gevminfit(data,cov,true,true,true)
                        reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                        if reject
                            return complexmodel
                        else
                            return chosenmodel
                        end
                    else
                        return chosenmodel
                    end
                else
                    if cube[2,2,2]
                        complexmodel = gevminfit(data,cov,true,true,true)
                        reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                        if reject
                            return complexmodel
                        else
                            return chosenmodel
                        end
                    else
                        return chosenmodel
                    end
                end
            end
        else
            if cube[1,2,1]
                complexmodel = gevminfit(data,cov,false,true,false)
                reject = modelhypothesistest(simplemodel,complexmodel,significance)
                if reject
                    chosenmodel = complexmodel
                else
                    chosenmodel = simplemodel
                end
                if cube[2,2,1]
                    complexmodel = gevminfit(data,cov,true,true,false)
                    reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                    if reject
                        chosenmodel = complexmodel
                    end
                    if cube[2,2,2]
                        complexmodel = gevminfit(data,cov,true,true,true)
                        reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                        if reject
                            return complexmodel
                        else
                            return chosenmodel
                        end
                    else
                        return chosenmodel
                    end
                else
                    if cube[1,2,2]
                        complexmodel = gevminfit(data,cov,false,true,true)
                        reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                        if reject
                            chosenmodel = complexmodel
                        end
                        if cube[2,2,2]
                            complexmodel = gevminfit(data,cov,true,true,true)
                            reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                            if reject
                                return complexmodel
                            else
                                return chosenmodel
                            end
                        else
                            return chosenmodel
                        end
                    else
                        if cube[2,2,2]
                            complexmodel = gevminfit(data,cov,true,true,true)
                            reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                            if reject
                                return complexmodel
                            else
                                return chosenmodel
                            end
                        else
                            return chosenmodel
                        end
                    end
                end
            else 
                if cube[1,1,2]
                    complexmodel = gevminfit(data,cov,false,false,true)
                    reject = modelhypothesistest(simplemodel,complexmodel,significance)
                    if reject
                        chosenmodel = complexmodel
                    else
                        chosenmodel = simplemodel
                    end
                    if cube[2,1,2]
                        complexmodel = gevminfit(data,cov,true,false,true)
                        reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                        if reject
                            chosenmodel = complexmodel
                        end
                        if cube[2,2,2]
                            complexmodel = gevminfit(data,cov,true,true,true)
                            reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                            if reject
                                return complexmodel
                            else
                                return chosenmodel
                            end
                        else
                            return chosenmodel
                        end
                    else
                        if cube[1,2,2]
                            complexmodel = gevminfit(data,cov,false,true,true)
                            reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                            if reject
                                chosenmodel = complexmodel
                            end
                            if cube[2,2,2]
                                complexmodel = gevminfit(data,cov,true,true,true)
                                reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                                if reject
                                    return complexmodel
                                else
                                    return chosenmodel
                                end
                            else
                                return chosenmodel
                            end
                        else
                            if cube[2,2,2]
                                complexmodel = gevminfit(data,cov,true,true,true)
                                reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                                if reject
                                    return complexmodel
                                else
                                    return chosenmodel
                                end
                            else
                                return chosenmodel
                            end
                        end
                    end
                else
                    if cube[2,2,1]
                        complexmodel = gevminfit(data,cov,true,true,false)
                        reject = modelhypothesistest(simplemodel,complexmodel,significance)
                        if reject
                            chosenmodel = complexmodel
                        else
                            chosenmodel = simplemodel
                        end
                        if cube[2,2,2]
                            complexmodel = gevminfit(data,cov,true,true,true)
                            reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                            if reject
                                return complexmodel
                            else
                                return chosenmodel
                            end
                        else
                            return chosenmodel
                        end
                    else
                        if cube[2,1,2]
                            complexmodel = gevminfit(data,cov,true,false,true)
                            reject = modelhypothesistest(simplemodel,complexmodel,significance)
                            if reject
                                chosenmodel = complexmodel
                            else
                                chosenmodel = simplemodel
                            end
                            if cube[2,2,2]
                                complexmodel = gevminfit(data,cov,true,true,true)
                                reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                                if reject
                                    return complexmodel
                                else
                                    return chosenmodel
                                end
                            else
                                return chosenmodel
                            end
                        else
                            if cube[1,2,2]
                                complexmodel = gevminfit(data,cov,false,true,true)
                                reject = modelhypothesistest(simplemodel,complexmodel,significance)
                                if reject
                                    chosenmodel = complexmodel
                                else
                                    chosenmodel = simplemodel
                                end
                                if cube[2,2,2]
                                    complexmodel = gevminfit(data,cov,true,true,true)
                                    reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                                    if reject
                                        return complexmodel
                                    else
                                        return chosenmodel
                                    end
                                else
                                    return chosenmodel
                                end
                            else
                                if cube[2,2,2]
                                    complexmodel = gevminfit(data,cov,true,true,true)
                                    reject = modelhypothesistest(simplemodel,complexmodel,significance)
                                    if reject
                                        return complexmodel
                                    else
                                        return simplemodel
                                    end
                                else
                                    return simplemodel
                                end
                            end
                        end
                    end
                end
            end
        end
    else
        if cube[2,1,1]
            simplemodel = gevminfit(data,cov,true,false,false)
            if cube[2,2,1]
                complexmodel = gevminfit(data,cov,true,true,false)
                reject = modelhypothesistest(simplemodel,complexmodel,significance)
                if reject
                    chosenmodel = complexmodel
                else
                    chosenmodel = simplemodel
                end
                if cube[2,2,2]
                    complexmodel = gevminfit(data,cov,true,true,true)
                    reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                    if reject
                        return complexmodel
                    else
                        return chosenmodel
                    end
                else
                    return chosenmodel
                end
            else
                if cube[2,1,2]
                    complexmodel = gevminfit(data,cov,true,false,true)
                    reject = modelhypothesistest(simplemodel,complexmodel,significance)
                    if reject
                        chosenmodel = complexmodel
                    else
                        chosenmodel = simplemodel
                    end
                    if cube[2,2,2]
                        complexmodel = gevminfit(data,cov,true,true,true)
                        reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                        if reject
                            return complexmodel
                        else
                            return chosenmodel
                        end
                    else
                        return chosenmodel
                    end
                else
                    if cube[2,2,2]
                        complexmodel = gevminfit(data,cov,true,true,true)
                        reject = modelhypothesistest(simplemodel,complexmodel,significance)
                        if reject
                            return complexmodel
                        else
                            return simplemodel
                        end
                    else
                        return simplemodel
                    end
                end
            end
        else
            if cube[1,2,1]
                simplemodel = gevminfit(data,cov,false,true,false)
                if cube[2,2,1]
                    complexmodel = gevminfit(data,cov,true,true,false)
                    reject = modelhypothesistest(simplemodel,complexmodel,significance)
                    if reject
                        chosenmodel = complexmodel
                    else
                        chosenmodel = simplemodel
                    end
                    if cube[2,2,2]
                        complexmodel = gevminfit(data,cov,true,true,true)
                        reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                        if reject
                            return complexmodel
                        else
                            return chosenmodel
                        end
                    else
                        return chosenmodel
                    end
                else
                    if cube[1,2,2]
                        complexmodel = gevminfit(data,cov,false,true,true)
                        reject = modelhypothesistest(simplemodel,complexmodel,significance)
                        if reject
                            chosenmodel = complexmodel
                        else
                            chosenmodel = simplemodel
                        end
                        if cube[2,2,2]
                            complexmodel = gevminfit(data,cov,true,true,true)
                            reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                            if reject
                                return complexmodel
                            else
                                return chosenmodel
                            end
                        else
                            return chosenmodel
                        end
                    else
                        if cube[2,2,2]
                            complexmodel = gevminfit(data,cov,true,true,true)
                            reject = modelhypothesistest(simplemodel,complexmodel,significance)
                            if reject
                                return complexmodel
                            else
                                return simplemodel
                            end
                        else
                            return simplemodel
                        end
                    end
                end
            else 
                if cube[1,1,2]
                    simplemodel = gevminfit(data,cov,false,false,true)
                    if cube[2,1,2]
                        complexmodel = gevminfit(data,cov,true,false,true)
                        reject = modelhypothesistest(simplemodel,complexmodel,significance)
                        if reject
                            chosenmodel = complexmodel
                        else
                            chosenmodel = simplemodel
                        end
                        if cube[2,2,2]
                            complexmodel = gevminfit(data,cov,true,true,true)
                            reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                            if reject
                                return complexmodel
                            else
                                return chosenmodel
                            end
                        else
                            return chosenmodel
                        end
                    else
                        if cube[1,2,2]
                            complexmodel = gevminfit(data,cov,false,true,true)
                            reject = modelhypothesistest(simplemodel,complexmodel,significance)
                            if reject
                                chosenmodel = complexmodel
                            else
                                chosenmodel = simplemodel
                            end
                            if cube[2,2,2]
                                complexmodel = gevminfit(data,cov,true,true,true)
                                reject = modelhypothesistest(chosenmodel,complexmodel,significance)
                                if reject
                                    return complexmodel
                                else
                                    return chosenmodel
                                end
                            else
                                return chosenmodel
                            end
                        else
                            if cube[2,2,2]
                                complexmodel = gevminfit(data,cov,true,true,true)
                                reject = modelhypothesistest(simplemodel,complexmodel,significance)
                                if reject
                                    return complexmodel
                                else
                                    return simplemodel
                                end
                            else
                                return simplemodel
                            end
                        end
                    end
                else
                    if cube[2,2,1]
                        simplemodel = gevminfit(data,cov,true,true,false)
                        if cube[2,2,2]
                            complexmodel = gevminfit(data,cov,true,true,true)
                            reject = modelhypothesistest(simplemodel,complexmodel,significance)
                            if reject
                                return complexmodel
                            else
                                return simplemodel
                            end
                        else
                            return simplemodel
                        end
                    else
                        if cube[2,1,2]
                            simplemodel = gevminfit(data,cov,true,false,true)
                            if cube[2,2,2]
                                complexmodel = gevminfit(data,cov,true,true,true)
                                reject = modelhypothesistest(simplemodel,complexmodel,significance)
                                if reject
                                    return complexmodel
                                else
                                    return simplemodel
                                end
                            else
                                return simplemodel
                            end
                        else
                            if cube[1,2,2]
                                simplemodel = gevminfit(data,cov,false,true,true)
                                if cube[2,2,2]
                                    complexmodel = gevminfit(data,cov,true,true,true)
                                    reject = modelhypothesistest(simplemodel,complexmodel,significance)
                                    if reject
                                        return complexmodel
                                    else
                                        return simplemodel
                                    end
                                else
                                    return simplemodel
                                end
                            end
                        end
                    end
                end
            end
        end
    end
end

                


                 




