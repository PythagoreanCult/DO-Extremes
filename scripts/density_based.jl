"""

"""


## Dependiencies
using NCDatasets, CairoMakie, Extremes, DataFrames, Distributions,StatsBase

## Loading data

ds = NCDataset("tempmin200CO2.nc","r")
amocds1 = NCDataset("cesmi6gat31rblc200.pop.MOC.nc","r")
amoc1 = amocds1["MOC"][:,:,:,2,:]
amocds2 = NCDataset("half_amoc200CO2.nc","r")
amoc2 = amocds2["MOC"]
amoc200 = vcat(amocice(amoc1),amocice(amoc2))

mintemp = ds["TSMN"]

dim1 = 96
dim2 = 48
len =  length(mintemp[1,1,:])
timeaxis = 10:10:7880
#mtemp200 = mintemp[elong, elat,:]

########### For Heinrich #####
ds = NCDataset("tempmin210CO2H.nc","r")
amocds1 = NCDataset("cesmi6gat31rblc210p05fwf.POP.MOC.nc","r")
amoc1 = amocds1["MOC"][:,:,:,2,:]
amocds2 = NCDataset("half_amoc210CO2H.nc","r")
amoc2 = amocds2["MOC"]
amoc210H = vcat(amocice(amoc1),amocice(amoc2))


mintemp = ds["TSMN"]

dim1 = 96
dim2 = 48
len =  length(mintemp[1,1,:])
timeaxis = 10:10:7880
mtemp210H = mintemp[elong, elat,:]












amoc = vcat(amocice(amoc1),amocice(amoc2))

landds = NCDataset("cesmi6gat31rblc200_02_211002_998902_clm2_decclimots.nc","r")
print(keys(landds))
topography = landds["topo"]
heatmap(landds["topo"])
yses = ds["lat"][:]
xses = ds["lon"][:]

elong = 90
elat = 40
getlonlat(90,40)
scatter(amoc,mintemp[elong,elat,:])
hist(mintemp[elong,elat,:],bins = 30)
lines(amoc)
lines(mintemp[elong,elat,2850:2900])

scatter(amoc[1:end-lag],mintemp[elong,elat,lag+1:end])
hist(mintemp[elong,elat,:],bins = 30)

scatter(amoc[lag+1:end],mintemp[elong,elat,1:end-lag])
hist(mintemp[elong,elat,:],bins = 30)

ccor = crosscor(amoc,mintemp[elong,elat,:])
lags = -floor(Int64,10*log10(size(amoc,1))):floor(Int64,10*log10(size(amoc,1)))

findmax(ccor)
lags[findmax(ccor)[2]]
lines(ccor)
lag = 36


cor(amoc,mintemp[elong,elat,:])
cor(amoc[6:end],mintemp[elong,elat,1:end-5])

normamoc = (amoc .- minimum(amoc)) / (maximum(amoc)-minimum(amoc))
normmintemp = (mintemp[elong,elat,:] .- minimum(mintemp[elong,elat,:])) / (maximum(mintemp[elong,elat,:])-minimum(mintemp[elong,elat,:]))

lines(normamoc[906:1106])
lines!(normmintemp[900:1100])
current_figure()

# AMOC seems to lag temperature D: in the cold blob. what if
lagsworld = zeros(dim1,dim2)
lags = -200:200
corrs = zeros(dim1,dim2)

for i in 1:dim1
    for j in 1:dim2
        ccor = crosscor(amoc,mintemp[i,j,:],lags)
        corrmax = findmax(ccor)
        
        if corrmax[1]<0
            lagindex = findmin(ccor)[2]
            corrvalue = findmin(ccor)[1]
        else
            lagindex = corrmax[2]
            corrvalue = corrmax[1]
        end
        corrs[i,j] = corrvalue
        println("long = ",i,", ","lat = ",j)
        if abs(corrvalue) < 0.4
            lagsworld[i,j] = NaN
        else
            lagsworld[i,j] = lags[lagindex]
        end
    end
end

#lagsworld = vcat(lagsworld[49:96,:],lagsworld[1:48,:])
#topography = vcat(topography[49:96,:],topography[1:48,:])


#heatmap(lagsworld)
#heatmap!(topography,colormap = (:grays,0.3))
#Colorbar(current_figure()[1,2],colorrange = (minimum(filter(!isnan,lagsworld)),maximum(filter(!isnan,lagsworld))))

xses = mintemp["lon"][:]
yses =  mintemp["lat"][:]
colour = :viridis
planetplot(xses,yses,lagsworld,zeros(dim1,dim2) .* NaN,topography,"Lag between the temperatures and the AMOC",colour,"Years",subtitlestring =L"correlation $>0.5$")
current_figure()

save("lags_world.png",current_figure())

planetplot(xses,yses,corrs,zeros(dim1,dim2) .* NaN,topography,"Correlation between the temperatures and the AMOC",colour,"Correlation",subtitlestring =nothing)

save("corrs_world.png",current_figure())





lagworldpositive = zeros(dim1,dim2)*NaN
lagworldnegative = zeros(dim1,dim2)*NaN
for i in 1:dim1
    for j in 1:dim2
        if lagsworld[i,j]>0
            lagworldpositive[i,j] = lagsworld[i,j]
        elseif lagsworld[i,j]< 0
            lagworldnegative[i,j] = lagsworld[i,j]
        end
    end
end
planetplot(xses,yses,lagworldpositive,zeros(dim1,dim2) .* NaN,topography,"Lag between the temperatures and the AMOC",colour,"Years",subtitlestring =L"correlation $>0.4$")
save("lagsworld_positive_0.4.png",current_figure())
planetplot(xses,yses,lagworldnegative,zeros(dim1,dim2) .* NaN,topography,"Lag between the temperatures and the AMOC",colour,"Years",subtitlestring =L"correlation $>0.4$")
save("lagsworld_negative_0.4.png",current_figure())


lagsworld[12+49,13]
#  34,12
findmax(-filter(!isnan,lagsworld))
findall(x-> x== -152.0, lagsworld)

lagsworld[1,5]
density_plotting_200(amoc,mintemp[34,12,:])
parameter_density_plotting(amoc,mintemp[34,12,:],250)
lines(mintemp[34,12,:])


ccor = crosscor(amoc,mintemp[34,12,:], -200:200)
ccor = crosscor(amoc,mintemp[elong,elat,:], -150:150)
lines(ccor)
corrmax = findmax(ccor)
if corrmax[1]<0
    lagindex = findmin(ccor)[2]
else
    lagindex = corrmax[2]
end
println("long = ",i,", ","lat = ",j)
lags[lagindex]
scatter(amoc,mintemp[1,5,:])


normamoc = (amoc .- minimum(amoc)) / (maximum(amoc)-minimum(amoc))
normmintemp = (mintemp[34,12,:] .- minimum(mintemp[34,12,:])) / (maximum(mintemp[34,12,:])-minimum(mintemp[34,12,:]))

lines(normamoc[900:2000])
lines!(normmintemp[900:2000])
current_figure()


### Tipping from cold to warm 992, 3519,5817,

lines(1:1040,mintemp[elong,elat,1:1040],color=:blue)
lines!(1040:1732,mintemp[elong,elat,1040:1732], color = :red)
lines!(1732:3569,mintemp[elong,elat,1732:3569],color=:blue)
lines!(3569:4237,mintemp[elong,elat,3569:4237], color = :red)
lines!(4237:5858,mintemp[elong,elat,4237:5858],color=:blue)
lines!(5858:6563,mintemp[elong,elat,5858:6563], color = :red)
lines!(6563:7898,mintemp[elong,elat,6563:end],color=:blue)
current_figure()
save("colorcodeSI.png", current_figure())
### Tipping from warm to cold 1632, 4137, 6463,

#transitions = ([(992,1040),(3519,3569),(5817,5858)],[(1632,1732),(4137,4237),(6463,6563)])
#################### Important case study locations! #####################################################

ximaxindex = findall(x->x==maximum(filter(!isnan,xis[:,:,2])),xis)
ximaxlong  = ximaxindex[1][1]
ximaxlat  = ximaxindex[1][2]
ximinindex = findall(x->x==minimum(filter(!isnan,xis[:,:,2])),xis)
ximinlong  = ximinindex[1][1]
ximinlat  = ximinindex[1][2]

ccor = crosscor(amoc,mintemp[ximinlong,ximinlat,:],lags)
corrmax = findmax(ccor)
if corrmax[1]<0
    lagindex = findmin(ccor)[2]
    corrvalue = findmin(ccor)[1]
else
    lagindex = corrmax[2]
    corrvalue = corrmax[1]
end

if abs(corrvalue) < 0.5
    lag = NaN
else
    lag = lags[lagindex]
end

lines(mintemp[ximinlong,ximinlat,:])
scatter(amoc[1:end-36],mintemp[ximaxlong,ximaxlat,37:end])
scatter(amoc[1:end-36],mintemp[ximinlong,ximinlat,37:end])
lines(mintemp[ximinlong,ximinlat,:])
lines(mintemp[ximinlong,ximinlat,:])

getlonlat(78,35)
getlonlat(61,37)
ximaxlong = 61
ximaxlat = 37
ximinlong = 78
ximinlat = 35
fig = parameter_density_plotting(amoc,mintemp[ximaxlong,ximaxlat,:],250)
fig = parameter_density_plotting_2(amoc,mintemp[ximaxlong,ximaxlat,:],250,12,23.5)

save("Regions_xi_max_200_2.png",fig)
fig = parameter_density_plotting(amoc,mintemp[ximinlong,ximinlat,:],250)
fig = parameter_density_plotting_2(amoc,mintemp[ximinlong,ximinlat,:],250,12,23.5)

save("Regions_xi_min_200_2.png",fig)

fig = density_plotting_200(amoc,mintemp[ximaxlong,ximaxlat,:])
save("Density_xi_max_200.png",fig)

fig = density_plotting_200(amoc,mintemp[ximinlong,ximinlat,:])
save("Density_xi_min_200.png",fig)

fig = parameter_density_plotting(amoc210H,mintemp[ximaxlong,ximaxlat,:],250)
save("Regions_xi_max_210H.png",fig)
fig = parameter_density_plotting(amoc210H,mintemp[ximinlong,ximinlat,:],250)
save("Regions_xi_min_210H.png",fig)

fig = density_plotting_200(amoc210H,mintemp[ximaxlong,ximaxlat,:])
save("Density_xi_max_210H.png",fig)

fig = density_plotting_200(amoc210H,mintemp[ximinlong,ximinlat,:])
save("Density_xi_min_210H.png",fig)





ccor = crosscor(amoc,mintemp[ximaxlong,ximaxlat,:])
findmax(ccor)
lines(ccor)
lag = 42







density_plotting_200(amoc,mintemp[ximaxlong,ximaxlat,:])



fig = parameter_density_plotting(amoc,mintemp[elong,elat,:],200)



musouthmaxindex = findall(x->x==maximum(filter(!isnan,mus[:,1:28,2])),mus)
musouthmaxlong = musouthmaxindex[1][1]
musouthmaxlat = musouthmaxindex[1][2]
getlonlat(13,13)
musouthmaxlat = 13
musouthmaxlong =13
musouthminindex = findall(x->x==minimum(filter(!isnan,mus[:,1:28,2])),mus)
musouthminlong = musouthminindex[1][1]
musouthminlat = musouthminindex[1][2]
getlonlat(90,11)

musouthminlong = 90 
musouthminlat = 11

density_plotting_200(amoc,mintemp[13,13,:])
fig = parameter_density_plotting(amoc,mintemp[82,11,:],250,0)
#fig = parameter_density_plotting(amoc210H,mintemp[82,11,:],250,0)
fig = parameter_density_plotting(amoc,mintemp[musouthmaxlong,musouthmaxlat,:],250)
fig = parameter_density_plotting_2(amoc,mintemp[musouthmaxlong,musouthmaxlat,:],250,12,23.5)

save("Regions_mu_south_max_200_2.png",fig)
fig = parameter_density_plotting_2(amoc,mintemp[musouthminlong,musouthminlat,:],250,12,23.5,0)
fig = parameter_density_plotting(amoc,mintemp[musouthminlong,musouthminlat,:],250,0)
save("Regions_mu_south_min_200_2.png",fig)


fig = density_plotting_200(amoc,mintemp[musouthmaxlong,musouthmaxlat,:])
save("Density_mu_south_max_200.png",fig)

fig = density_plotting_200(amoc,mintemp[musouthminlong,musouthminlat,:],0)
save("Density_mu_south_min_200.png",fig)



lines(mintemp[musouthmaxlong,musouthmaxlat,:])
scatter(amoc[1:end-36],mintemp[musouthmaxlong,musouthmaxlat,37:end])




mumaxindex = findall(x->x==maximum(filter(!isnan,mus[:,:,2])),mus)
mumaxlong  = mumaxindex[1][1]
mumaxlat  = mumaxindex[1][2]
muminindex = findall(x->x==minimum(filter(!isnan,mus[:,:,2])),mus)
muminlong  = muminindex[1][1]
muminlat  = muminindex[1][2]

getlonlat(28,32)
getlonlat(89,40)
lines(mintemp[mumaxlong,mumaxlat,:])
scatter(amoc[1:end-36],mintemp[mumaxlong,mumaxlat,37:end])
scatter(amoc[1:end-36],mintemp[muminlong,muminlat,37:end])
lines(mintemp[muminlong,muminlat,:])
lines(mintemp[muminlong,muminlat,:])

muminlong= 28
muminlat = 32
mumaxlong = 89
mumaxlat = 40

fig = parameter_density_plotting(amoc,mintemp[mumaxlong,mumaxlat,:],250)
fig = parameter_density_plotting_2(amoc,mintemp[mumaxlong,mumaxlat,:],250,12,23.5)

save("Regions_mu_max_200_2.png",fig)
fig = parameter_density_plotting(amoc,mintemp[muminlong,muminlat,:],250)
fig = parameter_density_plotting_2(amoc,mintemp[muminlong,muminlat,:],250,12,23.5)

save("Regions_mu_min_200_2.png",fig)


fig = parameter_density_plotting(amoc210H,mintemp[mumaxlong,mumaxlat,:],250)
save("Regions_mu_max_210H.png",fig)
fig = parameter_density_plotting(amoc210H,mintemp[muminlong,muminlat,:],250)
save("Regions_mu_min_210H.png",fig)



fig = density_plotting_200(amoc,mintemp[mumaxlong,mumaxlat,:])
save("Density_mu_max_200.png",fig)

fig = density_plotting_200(amoc,mintemp[muminlong,muminlat,:])
save("Density_mu_min_200.png",fig)





sigmamaxindex = findall(x->x==maximum(filter(!isnan,sigmas[:,:,2])),sigmas)
sigmamaxlong  = sigmamaxindex[1][1]
sigmamaxlat  = sigmamaxindex[1][2]
sigmaminindex = findall(x->x==minimum(filter(!isnan,sigmas[:,:,2])),sigmas)
sigmaminlong  = sigmaminindex[1][1]
sigmaminlat  = sigmaminindex[1][2]

getlonlat(89,41)
lines(mintemp[sigmamaxlong,sigmamaxlat,:])
scatter(amoc[1:end-36],mintemp[sigmamaxlong,sigmamaxlat,37:end])
scatter(amoc[1:end-36],mintemp[sigmaminlong,sigmaminlat,37:end])
lines(mintemp[sigmaminlong,sigmaminlat,:])
lines(mintemp[sigmaminlong,sigmaminlat,:])

#### Missing the sigmas for the parameter_density_plotting_2

fig = parameter_density_plotting(amoc,mintemp[sigmamaxlong,sigmamaxlat,:],250)
save("Regions_sigma_max_200.png",fig)
fig = parameter_density_plotting(amoc,mintemp[sigmaminlong,sigmaminlat,:],250)
save("Regions_sigma_min_200.png",fig)


fig = density_plotting_200(amoc,mintemp[sigmamaxlong,sigmamaxlat,:])
save("Density_sigma_max_200.png",fig)

fig = density_plotting_200(amoc,mintemp[sigmaminlong,sigmaminlat,:])
save("Density_sigma_min_200.png",fig)


sigmasouthmaxindex = findall(x->x==maximum(filter(!isnan,sigmas[:,1:28,2])),sigmas)
sigmasouthmaxlong = sigmasouthmaxindex[1][1]
sigmasouthmaxlat = sigmasouthmaxindex[1][2]
getlonlat(82,11)
sigmasouthminindex = findall(x->x==minimum(filter(!isnan,sigmas[:,1:28,2])),sigmas)
sigmasouthminlong = sigmasouthminindex[1][1]
sigmasouthminlat = sigmasouthminindex[1][2]
getlonlat(82,11)

#lines(amoc210H)
#save("AMOC_with_Heinrich_events_210CO2.png",current_figure())


fig = density_plotting_200(amoc,mintemp[sigmasouthmaxlong,sigmasouthmaxlat,:])
save("Density_sigma_south_max_200.png",fig)

fig = density_plotting_200(amoc,mintemp[sigmasouthminlong,sigmasouthminlat,:],0)
save("Density_sigma_south_min_200.png",fig)


fig = parameter_density_plotting(amoc,mintemp[sigmasouthmaxlong,sigmasouthmaxlat,:],250)
save("Regions_sigma_south_max_200.png",fig)
fig = parameter_density_plotting(amoc,mintemp[sigmasouthminlong,sigmasouthminlat,:],250,0)
save("Regions_sigma_south_min_200.png",fig)







### stationary example
#better maybe 9,21

lines(mintemp[10,20,:])
scatter(amoc,mintemp[10,20,:])
ccor = crosscor(amoc,mintemp[10,20,:],-200:200)
findmax(ccor)
lags[findmax(ccor)[2]]
lines(ccor)

getlonlat(10,13)

fig = parameter_density_plotting(amoc,mintemp[9,21,:],250)
fig = parameter_density_plotting_2(amoc,mintemp[9,21,:],250,12,23.5)

save("Regions_stationary_200_2.png",fig)


fig = density_plotting_200(amoc,mintemp[10,20,:])
save("Density_stationary_200.png",fig)



getlonlat(10,20)
scatter!(xses[28],yses[39], color = :red, marker = 'x',markersize = 15)

current_figure()



lines(mintemp[28,39,:])
scatter(amoc,mintemp[28,39,:])



fig = parameter_density_plotting(amoc,mintemp[28,39,:],250)
save("Regions__200.png",fig)




# Middle East

37,35
xses[11]
yses[34]

lines(mintemp[11,34,:])
scatter(amoc,mintemp[11,34,:])
ccor = crosscor(amoc,mintemp[11,34,:],-200:200)
findmax(ccor)
lags[findmax(ccor)[2]]
lines(ccor)


fig = parameter_density_plotting(amoc,mintemp[11,34,:],250)
fig = parameter_density_plotting(amoc,mintemp[11,34,:],250,0)
fig = parameter_density_plotting_2(amoc,mintemp[11,34,:],250,12,23.5)

save("Regions_Middle_East_200_2.png",fig)


fig = density_plotting_200(amoc,mintemp[11,34,:])
fig = density_plotting_200(amoc,mintemp[11,34,:],0)
save("Density_Middle_East_200.png",fig)


# Alaska


-154,65
xses[54]
yses[41]
getlonlat(54,41)


lines(mintemp[54,41,:])
scatter(amoc,mintemp[54,41,:])
ccor = crosscor(amoc,mintemp[54,41,:],-200:200)
findmin(ccor)
lags[findmin(ccor)[2]]
lines(ccor)



fig = parameter_density_plotting(amoc,mintemp[54,41,:],250)
fig = parameter_density_plotting_2(amoc,mintemp[54,41,:],250,12,23.5)

save("Regions_Alaska_200_2.png",fig)


fig = density_plotting_200(amoc,mintemp[54,41,:])
save("Density_Alaska_200.png",fig)






# Siberia


71,62
xses[20]
yses[41]
getlonlat(54,41)


lines(mintemp[20,41,:])
scatter(amoc,mintemp[20,41,:])
ccor = crosscor(amoc,mintemp[20,41,:],-200:200)
findmin(ccor)
lags[findmin(ccor)[2]]
lines(ccor)


fig = parameter_density_plotting(amoc,mintemp[20,41,:],250)
fig = parameter_density_plotting_2(amoc,mintemp[20,41,:],250,12,23.5)

save("Regions_siberia_200_2.png",fig)


fig = density_plotting_200(amoc,mintemp[20,41,:])
save("Density_Siberia_200.png",fig)




# South pacific


-130,-59
xses[50]
yses[9]
getlonlat(62,9)


lines(mintemp[62,9,:])
lines!(amoc .+230)
current_figure()
scatter(amoc,mintemp[62,9,:])
ccor = crosscor(amoc,mintemp[62,9,:],-200:200) #################### D:
findmax(ccor)
lags[findmax(ccor)[2]]
lines(ccor)



fig = parameter_density_plotting(amoc,mintemp[62,9,:],250)
fig = parameter_density_plotting(amoc,mintemp[62,9,:],250,0)
fig = parameter_density_plotting_2(amoc,mintemp[62,9,:],250,12,23.5)

save("Regions_South_Pacific_200_2.png",fig)


fig = density_plotting_200(amoc,mintemp[62,9,:])
fig = density_plotting_200(amoc,mintemp[62,9,:],0)
save("Density_South_Pacific_200.png",fig)

#### All World mean of minima 

allworldmean = [mean(mintemp[:,:,i]) for i in 1:len]
allworldminima = [minimum(mintemp[:,:,i]) for i in 1:len]

density_plotting_200(amoc,allworldmean)
save("world_average_minima.png",fig)
density_plotting_200(amoc,allworldminima)
save("world_minima_minima.png",fig)

parameter_density_plotting(amoc,allworldmean,250)
parameter_density_plotting(amoc,allworldminima,250)


####  Circle blob
#North atlantic area -60t to 0 W 40 to 65 N
elong
elat
trylong = 83
trylat = 37
getlonlat(trylong,trylat)
fig = density_plotting_200(amoc,mintemp[trylong,trylat,:])
fig = parameter_density_plotting(amoc,mintemp[trylong,trylat,:],250)




save("blob_200.png",fig)





####  Dipoles
# North pacific Dipoles

getlonlat(54,41) # This is the low location pole
planetplot(xses,yses,mus[:,:,2],stationary,topography, "Location change with AMOC")
scatter!(-360+xses[54],yses[41], color = :red, marker = 'x',markersize = 15)
current_figure()
planetplot(xses,yses,sigmas[:,:,2],stationary,topography, "Scale change with AMOC")


getlonlat(60,38) # This is the high location pole
planetplot(xses,yses,mus[:,:,2],stationary,topography, "Location change with AMOC")
scatter!(-360+xses[60],yses[38], color = :red, marker = 'x',markersize = 15)
current_figure()
planetplot(xses,yses,sigmas[:,:,2],stationary,topography, "Scale change with AMOC")


lines(mintemp[60,38,:])
scatter(amoc,mintemp[60,38,:])



fig = parameter_density_plotting(amoc,mintemp[60,38,:],250)
save("Dipole_Alaska_high_location_200.png",fig)


fig = density_plotting_200(amoc,mintemp[60,38,:])
save("Dipole_Alaska_high_location.png",fig)





getlonlat(63,37) # This is the low scale pole
planetplot(xses,yses,mus[:,:,2],stationary,topography, "Location change with AMOC")
scatter!(-360+xses[63],yses[37], color = :red, marker = 'x',markersize = 15)
current_figure()
planetplot(xses,yses,sigmas[:,:,2],stationary,topography, "Scale change with AMOC")


lines(mintemp[63,37,:])
scatter(amoc,mintemp[63,37,:])



fig = parameter_density_plotting(amoc,mintemp[63,37,:],250)
save("Dipole_Alaska_high_scale_200.png",fig)


fig = density_plotting_200(amoc,mintemp[63,37,:])
save("Dipole_Alaska_high_scale.png",fig)



# Antarctic Circumpolar Current/ Antarctic Convergence Zone dipole



-130,-59
xses[50]
yses[9]
getlonlat(62,9)
colour = :viridis
planetplot(xses,yses,-mus[:,:,2],stationary,topography, "Location change with AMOC",colour)
planetplot(xses,yses,sigmas[:,:,2],stationary,topography, "Scale change with AMOC", colour)
planetplot(xses,yses,xis[:,:,2],stationary,topography, "Shape change with AMOC",colour)

scatter!(-360+xses[68],yses[9], color = :red, marker = 'x',markersize = 15)
current_figure()
lines(mintemp[62,9,:])

density_plotting_200(amoc,mintemp[62,10,:])
parameter_density_plotting(amoc,mintemp[62,9,:],250)


lines(mintemp[67,10,:])
lines!(amoc .+230)
current_figure()
getlonlat(67,10)

density_plotting_200(amoc,mintemp[67,10,:])
parameter_density_plotting(amoc,mintemp[67,10,:],250)


density_plotting_200(amoc,mintemp[67,9,:])
parameter_density_plotting(amoc,mintemp[67,9,:],250)


density_plotting_200(amoc,mintemp[67,11,:])
parameter_density_plotting(amoc,mintemp[67,11,:],250)


# South American warm spot

scatter!(muminlong,muminlat, color = :red, marker = 'x',markersize = 15)
current_figure()

getlonlat(85,15)
lines(mintemp[85,15,:])

fig = density_plotting_200(amoc,mintemp[85,15,:])
save("Density_South_America.png",fig)

fig = parameter_density_plotting(amoc,mintemp[85,15,:],250)
fig = parameter_density_plotting_2(amoc,mintemp[85,15,:],250,12,23.5)

save("Regions_South_America_2.png",fig)





########### Fat tail for plot
fig = parameter_density_plotting(amoc,mintemp[90,40,:],300)
fig = parameter_density_plotting_2(amoc,mintemp[89,40,:],250,12,23.5)

save("Regions_fat_tail_2.png",fig)



##########3 NGRIP location ########
#### 75N 42W
getlonlat(86,45)
lines(mintemp[86,45,:])
density_plotting_200(amoc,mintemp[86,45,:])
parameter_density_plotting(amoc,mintemp[86,45,:],250)
parameter_density_plotting(amoc,avetemp[86,45,:],250)



########## Vostok location ########
#### 77S 106E
getlonlat(29,4)
lines(mintemp[29,4,:])
density_plotting_200(amoc200,mintemp[29,4,:],120)
parameter_density_plotting(amoc,mintemp[86,45,:],250)
parameter_density_plotting(amoc,avetemp[86,45,:],250)

lines(normalize_data(rolling_average(mintemp[29,4,:], 50)))
lines!(normalize_data(rolling_average(amoc200, 50)))

current_figure()


#### 78,35 check surroundings

lines(mintemp[79,35,:])