"""
This script produces the non-stationary fit of all data across the globe. The fit
produced will be selected by the following procedure. All models that converge are 
computed, then non-stationarity tests are performed to detect which parameters are 
significantly non-stationary.

Further down, the fits which produce fat tails are analised in more detail. 
"""

## Load dependencies
using NCDatasets, CairoMakie, Extremes, DataFrames, Distributions, StatsBase



## Load data
ds = NCDataset("tempmin200CO2.nc","r")
amocds1 = NCDataset("cesmi6gat31rblc200.pop.MOC.nc","r")
amoc1 = amocds1["MOC"][:,:,:,2,:]
amocds2 = NCDataset("half_amoc200CO2.nc","r")
amoc2 = amocds2["MOC"]

amoc = vcat(amocice(amoc1),amocice(amoc2))


landds = NCDataset("cesmi6gat31rblc200_02_211002_998902_clm2_decclimots.nc","r")
print(keys(landds))
topography =landds["topo"]
#heatmap(topography)


mintemp = ds["TSMN"]
dim1 = 96
dim2 = 48
len =  length(mintemp[1,1,:])
timeaxis = 10:10:7880


## Fit of the GEV for the minima

rlevels = zeros(dim1,dim2,len)
mus = zeros(dim1,dim2,2)
sigmas = zeros(dim1,dim2,2)
xis = zeros(dim1,dim2,2)
stationary = zeros(dim1,dim2)

planetfit = 0
exceptions = 0
significance = 0.00001
for i in 1:dim1
    for j in 1:dim2
        
        lags = -200:200
        ccor = crosscor(amoc,mintemp[i,j,:],lags)
        corrmax = findmax(ccor)
        if corrmax[1]<0
            lagindex = findmin(ccor)[2]
            corrvalue = findmin(ccor)[1]
        else
            lagindex = corrmax[2]
            corrvalue = corrmax[1]
        end
        if abs(corrvalue) < 0.3
            lag = 0
        elseif abs(corrvalue - ccor[201]) < 0.15
            lag = 0
        else
            lag = lags[lagindex]
        end
        upthres = 23.5
        downthres = 12
        amoccut,tempcut = divide_series(amoc,mintemp[i,j,:],lag,downthres,upthres)
        #if lag < 0
        planetfit = getbestminmodel(tempcut,amoccut,significance)
        #elseif lag > 0
            #planetfit = getbestminmodel(mintemp[i,j,lag+1:end],amoc[1:end-lag],significance)
        #else
            #planetfit = getbestminmodel(mintemp[i,j,:],amoc,significance)
        #end

        if !(typeof(planetfit)==MaximumLikelihoodAbstractExtremeValueModel{BlockMaxima{GeneralizedExtremeValue}})
            #rlevels[i,j,:] = rlevels[i,j,:] .+ NaN
            exceptions += 1
        else
            loc,sca,sha = whatisnonstationary(planetfit)
            if loc || sca || sha
                #rlevels[i,j,:] = returnlevelmin(planetfit,5)
                if loc
                    mus[i,j,1] = 1
                    mus[i,j,2] = planetfit.θ̂[2]
                    if sca
                        sigmas[i,j,1] = 1
                        sigmas[i,j,2] = planetfit.θ̂[4]
                        if sha
                            xis[i,j,1] = 1
                            xis[i,j,2] = planetfit.θ̂[6]
                        end
                    else
                        if sha
                            xis[i,j,1] = 1
                            xis[i,j,2] = planetfit.θ̂[5]
                        end
                    end
                else
                    if sca
                        sigmas[i,j,1] = 1
                        sigmas[i,j,2] = planetfit.θ̂[3]
                        if sha
                            xis[i,j,1] = 1
                            xis[i,j,2] = planetfit.θ̂[5]
                        end
                    else
                        if sha
                            xis[i,j,1] = 1
                            xis[i,j,2] = planetfit.θ̂[4]
                        end
                    end
                end                 
            else
                rlevels[i,j,:] = returnlevelmin(planetfit,5) * ones(len)
                stationary[i,j] = 1
            end                    
        end
        println((dim2*(i-1)+j)/(dim1*dim2)*100 ,"%")
    end
end

## Data post processing
exceptions

xses = mintemp["lon"][:]
yses =  mintemp["lat"][:]
replace!(mus,0.0=>NaN)
replace!(sigmas,0.0=>NaN)
replace!(xis,0.0=>NaN)
replace!(stationary,0.0=>NaN)
replace!(stationary,1.0=>0.0)


## Plotting
colour = :viridis
planetplot(xses,yses,-mus[:,:,2],stationary,topography, "Location change with AMOC",colour, L"$\mu_1$")
save("location_changes_200_99.999_viridis_cut.png",current_figure())
planetplot(xses,yses,sigmas[:,:,2],stationary,topography, "Scale change with AMOC", colour, L"$\sigma_1$")
save("scale_changes_200_99.999_viridis_cut.png",current_figure())
planetplot(xses,yses,xis[:,:,2],stationary,topography, "Shape change with AMOC",colour, L"$\xi_1$")
save("shape_changes_200_99.999_viridis_cut.png",current_figure())




################## Same for the Heinrich Events Data #############################

ds = NCDataset("tempmin210CO2H.nc","r")
amocds1 = NCDataset("cesmi6gat31rblc210p05fwf.POP.MOC.nc","r")
amoc1 = amocds1["MOC"][:,:,:,2,:]
amocds2 = NCDataset("half_amoc210CO2H.nc","r")
amoc2 = amocds2["MOC"]

amoc = vcat(amocice(amoc1),amocice(amoc2))


landds = NCDataset("cesmi6gat31rblc200_02_211002_998902_clm2_decclimots.nc","r")
print(keys(landds))

topography =landds["topo"]

mintemp = ds["TSMN"]

dim1 = 96
dim2 = 48
len =  length(mintemp[1,1,:])
timeaxis = 10:10:7880

ccor = crosscor(amoc,mintemp[elong,elat,:])
ccor = crosscor(amoc[1:end-36],mintemp[elong,elat,37:end])
findmax(ccor)
lines(ccor)
lag = 36

####### Planet GEVMin fit

rlevels = zeros(dim1,dim2,len-lag)
mus = zeros(dim1,dim2,2)
sigmas = zeros(dim1,dim2,2)
xis = zeros(dim1,dim2,2)
stationary = zeros(dim1,dim2)

planetfit = 0
#GEVlaws = AbstractArray{MaximumLikelihoodAbstractExtremeValueModel}(dim1,dim2)
exceptions = 0
for i in 1:dim1
    for j in 1:dim2
        planetfit = getbestminmodel(mintemp[i,j,lag+1:end],amoc[1:end-lag],0.01)
        #GEVlaws[i,j] = planetfit
        if !(typeof(planetfit)==MaximumLikelihoodAbstractExtremeValueModel{BlockMaxima{GeneralizedExtremeValue}})
            rlevels[i,j,:] = rlevels[i,j,:] .+ NaN
            exceptions += 1
        else
            loc,sca,sha = whatisnonstationary(planetfit)
            if loc || sca || sha
                rlevels[i,j,:] = returnlevelmin(planetfit,5)
                if loc
                    mus[i,j,1] = 1
                    mus[i,j,2] = planetfit.θ̂[2]
                    if sca
                        sigmas[i,j,1] = 1
                        sigmas[i,j,2] = planetfit.θ̂[4]
                        if sha
                            xis[i,j,1] = 1
                            xis[i,j,2] = planetfit.θ̂[6]
                        end
                    else
                        if sha
                            xis[i,j,1] = 1
                            xis[i,j,2] = planetfit.θ̂[5]
                        end
                    end
                else
                    if sca
                        sigmas[i,j,1] = 1
                        sigmas[i,j,2] = planetfit.θ̂[3]
                        if sha
                            xis[i,j,1] = 1
                            xis[i,j,2] = planetfit.θ̂[5]
                        end
                    else
                        if sha
                            xis[i,j,1] = 1
                            xis[i,j,2] = planetfit.θ̂[4]
                        end
                    end
                end                 
            else
                rlevels[i,j,:] = returnlevelmin(planetfit,5) * ones(len-lag)
                stationary[i,j] = 1
            end                    
        end
        println((dim2*(i-1)+j)/(dim1*dim2)*100 ,"%")
    end
end

exceptions


xses = mintemp["lon"][:]
yses =  mintemp["lat"][:]
replace!(mus,0.0=>NaN)
replace!(sigmas,0.0=>NaN)
replace!(xis,0.0=>NaN)
replace!(stationary,0.0=>NaN)
replace!(stationary,1.0=>0.0)


heatmap(stationary)
for i in 1:dim1
    for j in 1:dim2
        if stationary[i,j] == 0.0
            scatter!(i,j, color = :black, marker = 'x',markersize = 15)
        end
    end
end
current_figure()

planetplot(xses,yses,mus[:,:,2],stationary,topography, "Location change with AMOC")
save("location_changes_210H.png",current_figure())
planetplot(xses,yses,sigmas[:,:,2],stationary,topography, "Scale change with AMOC")
save("scale_changes_210H.png",current_figure())
planetplot(xses,yses,xis[:,:,2],stationary,topography, "Shape change with AMOC")
save("shape_changes_210H.png",current_figure())






## Fat tails

# Fat tails appear from ξ≥1/2 in theory 

lags = -200:200
amocdata = amoc
window = 250
xisfat = zeros(dim1,dim2,2,3)
amocx = zeros(dim1,dim2,2)
for i in 1:dim1
    for j in 1:dim2
        tempdata = mintemp[i,j,:]
        ccor = crosscor(amoc,mintemp[i,j,:],lags)
        corrmax = findmax(ccor)
        if corrmax[1]<0
            lagindex = findmin(ccor)[2]
            corrvalue = findmin(ccor)[1]
        else
            lagindex = corrmax[2]
            corrvalue = corrmax[1]
        end
        if abs(corrvalue) < 0.3
            lag = 0
        elseif abs(corrvalue - ccor[201]) < 0.15
            lag = 0
        else
            lag = lags[lagindex]
        end
        amoccut, tempcut = divide_series(amocdata,tempdata,lag,12,23.5)
        if lag < 0
            sortmin = sortslices(hcat(amoccut,tempcut),dims = 1)
        elseif lag > 0
            sortmin = sortslices(hcat(amoccut,tempcut),dims = 1)
        else
            sortmin = sortslices(hcat(amoccut,tempcut),dims = 1)
        end

        try
            fit = gevminfit(sortmin[i:i+window,2])
            intervals  = cintmin(fit,false,0.99)
            amocx[i,j,1] = mean(sortmin[i:i+window,1])
            xisfat[i,j,1,1] = shape(fit)[1]
            xisfat[i,j,1,2] = intervals[3][1]
            xisfat[i,j,1,3] = intervals[3][2]
        catch
            print("Ouch!")
            xisfat[i,j,1,1] = NaN
            xisfat[i,j,1,2] = NaN
            xisfat[i,j,1,3] = NaN
            continue
        end
        try
            fit = gevminfit(sortmin[length(amoccut)-window:length(amoccut),2])
            intervals  = cintmin(fit,false,0.99)
            amocx[i,j,2] = mean(sortmin[length(amoccut)-window:length(amoccut),1])
            xisfat[i,j,2,1] = shape(fit)[1]
            xisfat[i,j,2,2] = intervals[3][1]
            xisfat[i,j,2,3] = intervals[3][2]
        catch
            print("Ouch!")
            xisfat[i,j,2,1] = NaN
            xisfat[i,j,2,2] = NaN
            xisfat[i,j,2,3] = NaN
            continue
        end
        println((dim1*(i-1)+j)/(dim1*dim2)*100 ,"%")
    end
end


xifatindex= findall(x->x>1/2,xisfat[:,:,:,2])
xifatindex[3][1]



topography = vcat(topography[49:96,:],topography[1:48,:])
heatmap(topography)
for i in 1:length(xifatindex)
    xilong = xifatindex[i][1]
    xilat = xifatindex[i][2]
    scatter!(xilong,xilat, color = :red, marker = 'x',markersize = 15)
    heatmap!()
end
current_figure()


xses = mintemp["lon"][:]
yses =  mintemp["lat"][:]

fig = fat_tail_plotting2(xses,yses,xisfat,topography)

save("fat_tails_2.png",fig)