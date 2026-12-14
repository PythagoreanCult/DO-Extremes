using NCDatasets, CairoMakie, Extremes, DataFrames, Distributions,StatsBase

ds = NCDataset("tempmin200CO2.nc","r")
amocds1 = NCDataset("cesmi6gat31rblc200.pop.MOC.nc","r")
amoc1 = amocds1["MOC"][:,:,:,2,:]
amocds2 = NCDataset("half_amoc200CO2.nc","r")
amoc2 = amocds2["MOC"]

amoc = vcat(amocice(amoc1),amocice(amoc2))

landds = NCDataset("cesmi6gat31rblc200_02_211002_998902_clm2_decclimots.nc","r")
print(keys(landds))

topography = landds["topo"]

mintemp = ds["TSMN"]

dim1 = 96
dim2 = 48
len =  length(mintemp[1,1,:])
timeaxis = 10:10:7880







###### Extrapolation in AMOC strenght
# De Bilt ≈ 5,52 thus
getlonlat(2,39)

deBiltlong = 2
deBiltlat = 39
scatter!(elong,elat, color = :red, marker = 'x',markersize = 15)
current_figure()

scatter(amoc,mintemp[80,27,:])
parameter_density_plotting(amoc,mintemp[2,39,:],250)
save("extrapolation_parameters_de_Bilt.png",current_figure())
amocx,mus,sigmas,xis = get_amoc_parameters(amoc,mintemp[2,39,:],250)

amocdata = amoc
tempdata = mintemp[deBiltlong,deBiltlat,:]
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
downthres = 12
upthres = 23.5
partition = get_states_partition(amocdata,downthres,upthres)
stadial_to_inter = partition[1]
inter_to_stadial = partition[2]
even = length(stadial_to_inter) == length(inter_to_stadial)
amocstadial = vcat(amocdata[1:stadial_to_inter[1][1]-1],amocdata[inter_to_stadial[1][2]+1:stadial_to_inter[2][1]])
tempstadial = vcat(tempdata[1:stadial_to_inter[1][1]-1+lag],tempdata[inter_to_stadial[1][2]+1+lag:stadial_to_inter[2][1]+lag])
for i in 2:length(inter_to_stadial)-1
    amocstadial = vcat(amocstadial,amocdata[inter_to_stadial[i][2]+1:stadial_to_inter[i+1][1]+1])
    tempstadial = vcat(tempstadial,tempdata[inter_to_stadial[i][2]+1+lag:stadial_to_inter[i+1][1]+lag+1])

end
if even
    amocstadial = vcat(amocstadial,amocdata[inter_to_stadial[end][2]+1:end])
    tempstadial = vcat(tempstadial,tempdata[inter_to_stadial[end][2]+1+lag:end])
end

amocinter = []
tempinter = []
for i in 1:length(inter_to_stadial)
    amocinter = vcat(amocinter,amocdata[stadial_to_inter[i][2]+1:inter_to_stadial[i][1]-1])
    tempinter = vcat(tempinter,tempdata[stadial_to_inter[i][2]+1+lag:inter_to_stadial[i][1]-1+lag])

end
if !even
    amocinter = vcat(amocinter,amocdata[stadial_to_inter[end][2]+1:end])
    tempinter = vcat(tempinter,tempdata[stadial_to_inter[end][2]+1+lag:end])
end


amocxstadial,musstadial,sigmasstadial,xisstadial = get_amoc_parameters(amocstadial,tempstadial,window,lag)
amocxinter,musinter,sigmasinter,xisinter = get_amoc_parameters(amocinter,tempinter,window,lag)


#amoccut,tempcut = divide_series(amocdata,tempdata, lag, downthres,upthres)


musolinter = fit_to_line(amocxinter,musinter[:,1])
musolstadial = fit_to_line(amocxstadial,musstadial[:,1])
musolhighinter = fit_to_line(amocxinter,musinter[:,2])
musolhighstadial = fit_to_line(amocxstadial,musstadial[:,2])
musollowinter = fit_to_line(amocxinter,musinter[:,3])
musollowstadial = fit_to_line(amocxstadial,musstadial[:,3])

amocfitstadial = range(0,maximum(amocxstadial),50)
amocfitinter = range(minimum(amocxinter),30,50)


mufitinter =  amocfitinter*musolinter[2] .+ musolinter[1]
mufitstadial =  amocfitstadial*musolstadial[2] .+ musolstadial[1]
mufithighinter = amocfitinter*musolhighinter[2] .+ musolhighinter[1]
mufithighstadial = amocfitstadial*musolhighstadial[2] .+ musolhighstadial[1]
mufitlowinter =  amocfitinter*musollowinter[2] .+ musollowinter[1]
mufitlowstadial =  amocfitstadial*musollowstadial[2] .+ musollowstadial[1]

f = Figure(size = (500,1200))
ax1 = Axis(f[1,1], xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20, xlabel = "AMOC strenght (sv)", ylabel = L"$\mu$")
lines!(ax1,amocxinter,musinter[:,1], color= Makie.wong_colors()[1])
lines!(ax1,amocxstadial,musstadial[:,1],color= Makie.wong_colors()[1])
band!(ax1,amocfitinter,mufitlowinter,mufithighinter, color = (:blue,0.2))
band!(ax1,amocfitstadial,mufitlowstadial,mufithighstadial, color = (:blue,0.2))
lines!(ax1,amocfitinter,mufitinter,color =:red)
lines!(ax1,amocfitstadial,mufitstadial,color =:red)


sigmasolinter = fit_to_line(amocxinter,sigmasinter[:,1])
sigmasolstadial = fit_to_line(amocxstadial,sigmasstadial[:,1])
sigmasolhighinter = fit_to_line(amocxinter,sigmasinter[:,2])
sigmasolhighstadial = fit_to_line(amocxstadial,sigmasstadial[:,2])
sigmasollowinter = fit_to_line(amocxinter,sigmasinter[:,3])
sigmasollowstadial = fit_to_line(amocxstadial,sigmasstadial[:,3])

sigmafitinter =  amocfitinter*sigmasolinter[2] .+ sigmasolinter[1]
sigmafitstadial =  amocfitstadial*sigmasolstadial[2] .+ sigmasolstadial[1]
sigmafithighinter = amocfitinter*sigmasolhighinter[2] .+ sigmasolhighinter[1]
sigmafithighstadial = amocfitstadial*sigmasolhighstadial[2] .+ sigmasolhighstadial[1]
sigmafitlowinter =  amocfitinter*sigmasollowinter[2] .+ sigmasollowinter[1]
sigmafitlowstadial =  amocfitstadial*sigmasollowstadial[2] .+ sigmasollowstadial[1]


ax2 = Axis(f[2,1], xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20, xlabel = "AMOC strenght (sv)", ylabel = L"$\sigma$")

lines!(ax2,amocxstadial,sigmasstadial[:,1], color= Makie.wong_colors()[1])
lines!(ax2,amocxinter,sigmasinter[:,1], color= Makie.wong_colors()[1])
band!(ax2,amocfitinter,sigmafitlowinter,sigmafithighinter, color = (:blue,0.2))
band!(ax2,amocfitstadial,sigmafitlowstadial,sigmafithighstadial, color = (:blue,0.2))
lines!(ax2,amocfitinter,sigmafitinter,color =:red)
lines!(ax2,amocfitstadial,sigmafitstadial,color =:red)


xisolinter = fit_to_line(amocxinter,xisinter[:,1])
xisolstadial = fit_to_line(amocxstadial,xisstadial[:,1])
xisolhighinter = fit_to_line(amocxinter,xisinter[:,2])
xisolhighstadial = fit_to_line(amocxstadial,xisstadial[:,2])
xisollowinter = fit_to_line(amocxinter,xisinter[:,3])
xisollowstadial = fit_to_line(amocxstadial,xisstadial[:,3])

xifitinter =  amocfitinter*xisolinter[2] .+ xisolinter[1]
xifitstadial =  amocfitstadial*xisolstadial[2] .+ xisolstadial[1]
xifithighinter = amocfitinter*xisolhighinter[2] .+ xisolhighinter[1]
xifithighstadial = amocfitstadial*xisolhighstadial[2] .+ xisolhighstadial[1]
xifitlowinter =  amocfitinter*xisollowinter[2] .+ xisollowinter[1]
xifitlowstadial =  amocfitstadial*xisollowstadial[2] .+ xisollowstadial[1]


ax3 = Axis(f[3,1], xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20, xlabel = "AMOC strenght (sv)", ylabel = L"$\xi$")
lines!(ax3,amocxinter,xisinter[:,1], color= Makie.wong_colors()[1])
lines!(ax3,amocxstadial,xisstadial[:,1], color= Makie.wong_colors()[1])
band!(ax3,amocfitinter,xifitlowinter,xifithighinter, color = (:blue,0.2))
band!(ax3,amocfitstadial,xifitlowstadial,xifithighstadial, color = (:blue,0.2))
lines!(ax3,amocfitinter,xifitinter,color =:red)
lines!(ax3,amocfitstadial,xifitstadial,color =:red)

f
save("extrapolation_fit_de_Bilt_cut.png",f)

rlevels10inter = [returnlevelmin(GeneralizedExtremeValue(-mufitinter[i],sigmafitinter[i],xifitinter[i]),10) for i in 1:length(amocfitinter)]
rlevels10stadial = [returnlevelmin(GeneralizedExtremeValue(-mufitstadial[i],sigmafitstadial[i],xifitstadial[i]),10) for i in 1:length(amocfitstadial)]
rlevels10lowinter = [returnlevelmin(GeneralizedExtremeValue(-mufitlowinter[i],sigmafithighinter[i],xifitlowinter[i]),10) for i in 1:length(amocfitinter)]
rlevels10lowstadial = [returnlevelmin(GeneralizedExtremeValue(-mufitlowstadial[i],sigmafithighstadial[i],xifitlowstadial[i]),10) for i in 1:length(amocfitstadial)]
rlevels10highinter = [returnlevelmin(GeneralizedExtremeValue(-mufithighinter[i],sigmafithighinter[i],xifithighinter[i]),10) for i in 1:length(amocfitinter)]
rlevels10highstadial = [returnlevelmin(GeneralizedExtremeValue(-mufithighstadial[i],sigmafithighstadial[i],xifithighstadial[i]),10) for i in 1:length(amocfitstadial)]

lines(amocfitinter,rlevels10inter,axis=(;xlabel = "AMOC strenght (sv)",ylabel = "10yr return level (K)", xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20),color = :red)
lines!(amocfitstadial,rlevels10stadial,color = :red)
band!(amocfitinter,rlevels10lowinter,rlevels10highinter,color = (:blue,0.2))
band!(amocfitstadial,rlevels10lowstadial,rlevels10highstadial,color = (:blue,0.2))
current_figure()
save("extrapolation_10yr_return_level_de_Bilt_cut.png",current_figure())



##### "Analogous" Climate


heatmap(topography)
scatter!(94,36, color = :red, marker = 'x',markersize = 15)
current_figure()


tempdata = mintemp[95,37,:]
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
downthres = 12
upthres = 23.5
partition = get_states_partition(amocdata,downthres,upthres)
stadial_to_inter = partition[1]
inter_to_stadial = partition[2]
even = length(stadial_to_inter) == length(inter_to_stadial)
amocstadial = vcat(amocdata[1:stadial_to_inter[1][1]-1],amocdata[inter_to_stadial[1][2]+1:stadial_to_inter[2][1]])
tempstadial = vcat(tempdata[1:stadial_to_inter[1][1]-1+lag],tempdata[inter_to_stadial[1][2]+1+lag:stadial_to_inter[2][1]+lag])
for i in 2:length(inter_to_stadial)-1
    amocstadial = vcat(amocstadial,amocdata[inter_to_stadial[i][2]+1:stadial_to_inter[i+1][1]+1])
    tempstadial = vcat(tempstadial,tempdata[inter_to_stadial[i][2]+1+lag:stadial_to_inter[i+1][1]+lag+1])

end
if even
    amocstadial = vcat(amocstadial,amocdata[inter_to_stadial[end][2]+1:end])
    tempstadial = vcat(tempstadial,tempdata[inter_to_stadial[end][2]+1+lag:end])
end

amocinter = []
tempinter = []
for i in 1:length(inter_to_stadial)
    amocinter = vcat(amocinter,amocdata[stadial_to_inter[i][2]+1:inter_to_stadial[i][1]-1])
    tempinter = vcat(tempinter,tempdata[stadial_to_inter[i][2]+1+lag:inter_to_stadial[i][1]-1+lag])

end
if !even
    amocinter = vcat(amocinter,amocdata[stadial_to_inter[end][2]+1:end])
    tempinter = vcat(tempinter,tempdata[stadial_to_inter[end][2]+1+lag:end])
end


amocxstadial,musstadial,sigmasstadial,xisstadial = get_amoc_parameters(amocstadial,tempstadial,window,lag)
amocxinter,musinter,sigmasinter,xisinter = get_amoc_parameters(amocinter,tempinter,window,lag)
minimum(sigmasstadial)
lines(sigmasstadial[:,1])
lines(musstadial[:,1])
#=
musol = fit_to_tipping_model(amocx,mus[:,1])
musolhigh = fit_to_tipping_model(amocx,mus[:,2])
musollow = fit_to_tipping_model(amocx,mus[:,3])

amocfit = range(0,30,100)

mufit = tipping_model(amocfit,musol)
mufithigh = tipping_model(amocfit,musolhigh)
mufitlow = tipping_model(amocfit,musollow)

f = Figure(size = (500,1200))
ax1 = Axis(f[1,1], xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20, xlabel = "AMOC strenght (sv)", ylabel = L"$\mu$")
lines!(ax1,amocx,mus[:,1])
band!(ax1,amocfit,mufitlow,mufithigh, color = (:blue,0.2))
lines!(ax1,amocfit,mufit,color =:red)

sigmasol = fit_to_tipping_model(amocx,sigmas[:,1],[maximum(sigmas[:,1])-1,0.0,18,0.0, sigmas[end,1]-sigmas[1,1],0.9])
sigmasolhigh = fit_to_tipping_model(amocx,sigmas[:,2])
sigmasollow = fit_to_tipping_model(amocx,sigmas[:,3])

#lines(amocx,tipping_model(amocx,[ 4.856127770870939, 0.2951076784647335, 17.382250769220107, 0.47004722843796043, -11.959343908963216,  2.042490296824983]))
#lines!(amocx,sigmas[:,1])
current_figure()

sigmafit = tipping_model(amocfit,sigmasol)
sigmafithigh = tipping_model(amocfit,sigmasolhigh)
sigmafitlow = tipping_model(amocfit, sigmasollow)

ax2 = Axis(f[2,1], xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20, xlabel = "AMOC strenght (sv)", ylabel = L"$\sigma$")

lines!(ax2,amocx,sigmas[:,1])
band!(ax2,amocfit,sigmafitlow,sigmafithigh, color = (:blue,0.2))
lines!(ax2,amocfit,sigmafit,color =:red)


xisol = fit_to_line(amocx,xis[:,1])
xisolhigh = fit_to_line(amocx,xis[:,2])
xisollow = fit_to_line(amocx,xis[:,3])


xifit = amocfit*xisol[2] .+ xisol[1]
xifithigh = amocfit*xisolhigh[2] .+ xisolhigh[1]
xifitlow = amocfit*xisollow[2] .+ xisollow[1]

ax3 = Axis(f[3,1], xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20, xlabel = "AMOC strenght (sv)", ylabel = L"$\xi$")
lines!(ax3,amocx,xis[:,1])
band!(ax3,amocfit,xifitlow,xifithigh, color = (:blue,0.2))
lines!(ax3,amocfit,xifit,color =:red)

f
save("extrapolation_fit_analogous.png",f)

rlevels10 = [returnlevelmin(GeneralizedExtremeValue(-mufit[i],sigmafit[i],xifit[i]),10) for i in 1:length(amocfit)]
rlevels10low = [returnlevelmin(GeneralizedExtremeValue(-mufitlow[i],sigmafithigh[i],xifitlow[i]),10) for i in 1:length(amocfit)]
rlevels10high = [returnlevelmin(GeneralizedExtremeValue(-mufithigh[i],sigmafithigh[i],xifithigh[i]),10) for i in 1:length(amocfit)]

lines(amocfit,rlevels10,axis=(;xlabel = "AMOC strenght (sv)",ylabel = "10yr return level (K)", xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20),color = :red)
band!(amocfit,rlevels10low,rlevels10high,color = (:blue,0.2))
current_figure()
save("extrapolation_10yr_return_level_analogous.png",current_figure())

=#

### Analogous climate B



amocx,mus,sigmas,xis = get_amoc_parameters(amoc,mintemp[95,37,:],250)

#=
musol = fit_to_tipping_model(amocx,mus[:,1])
musolhigh = fit_to_tipping_model(amocx,mus[:,2])
musollow = fit_to_tipping_model(amocx,mus[:,3])

amocfit = range(0,30,100)

mufit = tipping_model(amocfit,musol)
mufithigh = tipping_model(amocfit,musolhigh)
mufitlow = tipping_model(amocfit,musollow)

f = Figure(size = (500,1200))
ax1 = Axis(f[1,1], xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20, xlabel = "AMOC strenght (sv)", ylabel = L"$\mu$")
lines!(ax1,amocx,mus[:,1])
band!(ax1,amocfit,mufitlow,mufithigh, color = (:blue,0.2))
lines!(ax1,amocfit,mufit,color =:red)

sigmasol = fit_to_tipping_model(amocx,sigmas[:,1],[maximum(sigmas[:,1])-1,0.0,18,0.0, sigmas[end,1]-sigmas[1,1],0.9])
sigmasolhigh = fit_to_tipping_model(amocx,sigmas[:,2])
sigmasollow = fit_to_tipping_model(amocx,sigmas[:,3])

#lines(amocx,tipping_model(amocx,[ 4.856127770870939, 0.2951076784647335, 17.382250769220107, 0.47004722843796043, -11.959343908963216,  2.042490296824983]))
#lines!(amocx,sigmas[:,1])
current_figure()

sigmafit = tipping_model(amocfit,sigmasol)
sigmafithigh = tipping_model(amocfit,sigmasolhigh)
sigmafitlow = tipping_model(amocfit, sigmasollow)

ax2 = Axis(f[2,1], xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20, xlabel = "AMOC strenght (sv)", ylabel = L"$\sigma$")

lines!(ax2,amocx,sigmas[:,1])
band!(ax2,amocfit,sigmafitlow,sigmafithigh, color = (:blue,0.2))
lines!(ax2,amocfit,sigmafit,color =:red)


xisol = fit_to_line(amocx,xis[:,1])
xisolhigh = fit_to_line(amocx,xis[:,2])
xisollow = fit_to_line(amocx,xis[:,3])


xifit = amocfit*xisol[2] .+ xisol[1]
xifithigh = amocfit*xisolhigh[2] .+ xisolhigh[1]
xifitlow = amocfit*xisollow[2] .+ xisollow[1]

ax3 = Axis(f[3,1], xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20, xlabel = "AMOC strenght (sv)", ylabel = L"$\xi$")
lines!(ax3,amocx,xis[:,1])
band!(ax3,amocfit,xifitlow,xifithigh, color = (:blue,0.2))
lines!(ax3,amocfit,xifit,color =:red)

f
save("extrapolation_fit_analogous.png",f)=#
findall(x->x==0.0, musstadial)
musstadial = vcat(musstadial[1:1520,:],musstadial[1522:end,:])
sigmasstadial = vcat(sigmasstadial[1:1520,:],sigmasstadial[1522:end,:])
xisstadial = vcat(xisstadial[1:1520,:],xisstadial[1522:end,:])
amocxstadial = vcat(amocxstadial[1:1520],amocxstadial[1522:end])
rlevels10inter = [returnlevelmin(GeneralizedExtremeValue(-musinter[i,1],sigmasinter[i,1],xisinter[i,1]),10) for i in 1:length(amocxinter)]
rlevels10stadial = [returnlevelmin(GeneralizedExtremeValue(-musstadial[i,1],sigmasstadial[i,1],xisstadial[i,1]),10) for i in 1:length(amocxstadial)]
rlevels10lowinter = [returnlevelmin(GeneralizedExtremeValue(-musinter[i,3],sigmasinter[i,3],xisinter[i,3]),10) for i in 1:length(amocxinter)]
rlevels10lowstadial = [returnlevelmin(GeneralizedExtremeValue(-musstadial[i,3],sigmasstadial[i,3],xisstadial[i,3]),10) for i in 1:length(amocxstadial)]
rlevels10highinter = [returnlevelmin(GeneralizedExtremeValue(-musinter[i,2],sigmasinter[i,2],xisinter[i,2]),10) for i in 1:length(amocxinter)]
rlevels10highstadial = [returnlevelmin(GeneralizedExtremeValue(-musstadial[i,2],sigmasstadial[i,2],xisstadial[i,2]),10) for i in 1:length(amocxstadial)]

lines(amocxstadial,rlevels10stadial,axis=(;xlabel = "AMOC strenght (sv)",ylabel = "10yr return level (K)", xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20),color = :red)
lines!(amocxinter,rlevels10inter,color = :red)
band!(amocxstadial,rlevels10lowstadial,rlevels10highstadial,color = (:blue,0.2))
band!(amocxinter,rlevels10lowinter,rlevels10highinter,color = (:blue,0.2))
current_figure()
save("extrapolation_10yr_return_level_analogous_B_cut.png",current_figure())





## RPC 4.5 attempt


## Averages

average = vec(mean(mean(avetemp[:,:,:],dims=1),dims=2))

lines(average)
density_plotting_200(average,mintemp[10,20,:])
parameter_density_plotting(average,mintemp[10,20,:],250)

# De Bilt ≈ 5,52 thus
getlonlat(2,39)

deBiltlong = 2
deBiltlat = 39
scatter!(elong,elat, color = :red, marker = 'x',markersize = 15)
current_figure()

scatter(average,mintemp[80,27,:])
parameter_density_plotting(average,mintemp[2,39,:],250)
save("extrapolation_parameters_de_Bilt.png",current_figure())
avex,mus,sigmas,xis = get_amoc_parameters(average,mintemp[2,39,:],250)


musol = fit_to_tipping_model(avex,mus[:,1])
musolhigh = fit_to_tipping_model(avex,mus[:,2])
musollow = fit_to_tipping_model(avex,mus[:,3])

avefit = range(minimum(average),maximum(average),100)

mufit = tipping_model(avefit,musol)
mufithigh = tipping_model(avefit,musolhigh)
mufitlow = tipping_model(avefit,musollow)

f = Figure(size = (500,1200))
ax1 = Axis(f[1,1], xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20, xlabel = "AMOC strenght (sv)", ylabel = L"$\mu$")
lines!(ax1,avex,mus[:,1])
band!(ax1,avefit,mufitlow,mufithigh, color = (:blue,0.2))
lines!(ax1,avefit,mufit,color =:red)

sigmasol = fit_to_tipping_model(avex,sigmas[:,1])
sigmasolhigh = fit_to_tipping_model(avex,sigmas[:,2])
sigmasollow = fit_to_tipping_model(avex,sigmas[:,3])


sigmafit = tipping_model(avefit,sigmasol)
sigmafithigh = tipping_model(avefit,sigmasolhigh)
sigmafitlow = tipping_model(avefit,sigmasollow)

ax2 = Axis(f[2,1], xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20, xlabel = "AMOC strenght (sv)", ylabel = L"$\sigma$")

lines!(ax2,avex,sigmas[:,1])
band!(ax2,avefit,sigmafitlow,sigmafithigh, color = (:blue,0.2))
lines!(ax2,avefit,sigmafit,color =:red)


xisol = fit_to_line(avex,xis[:,1])
xisolhigh = fit_to_line(avex,xis[:,2])
xisollow = fit_to_line(avex,xis[:,3])


xifit = avefit*xisol[2] .+ xisol[1]
xifithigh = avefit*xisolhigh[2] .+ xisolhigh[1]
xifitlow = avefit*xisollow[2] .+ xisollow[1]

ax3 = Axis(f[3,1], xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20, xlabel = "AMOC strenght (sv)", ylabel = L"$\xi$")
lines!(ax3,avex,xis[:,1])
band!(ax3,avefit,xifitlow,xifithigh, color = (:blue,0.2))
lines!(ax3,avefit,xifit,color =:red)

f
save("extrapolation_fit_de_Bilt_average.png",f)

rlevels10 = [returnlevelmin(GeneralizedExtremeValue(-mufit[i],sigmafit[i],xifit[i]),10) for i in 1:length(avefit)]
rlevels10low = [returnlevelmin(GeneralizedExtremeValue(-mufitlow[i],sigmafithigh[i],xifitlow[i]),10) for i in 1:length(avefit)]
rlevels10high = [returnlevelmin(GeneralizedExtremeValue(-mufithigh[i],sigmafithigh[i],xifithigh[i]),10) for i in 1:length(avefit)]

lines(avefit,rlevels10,axis=(;xlabel = "AMOC strenght (sv)",ylabel = "10yr return level (K)", xlabelsize = 20, ylabelsize = 20,xticklabelsize = 20, yticklabelsize =20),color = :red)
band!(avefit,rlevels10low,rlevels10high,color = (:blue,0.2))
current_figure()
