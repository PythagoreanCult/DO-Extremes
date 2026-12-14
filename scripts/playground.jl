using NCDatasets, CairoMakie, Extremes, GLMakie
ds = NCDataset("cesmi6gat31rblc210_01_211001_998901_cam2_decclimots.nc","r")
amocds = NCDataset("amoc_210_ppm.nc","r")
amoc = amocds["MOC"][:,1]

mintemp = ds["TSMN"]
maxtemp[96,48,:]

heatmap(mintemp[:,:,700])

dim1 = 96
dim2 = 48
len =  length(mintemp[1,1,:])


fig = Figure()
ax = Axis(fig[1,1])
for i in 1:dim1
    for j in 1:dim2
        lines!(ax,mintemp[i,j,:])
    end
end
current_figure()

ds["time"]
keys(ds)

lines(mintemp[50,1,:])
lines(mintemp[15,10,:])



fit = gevfit(mintemp[50,1,:])
diagnosticplots(fit)

fit = gevfit(mintemp[15,10,:])
diagnosticplots(fit)

runmax = 0 
indexi = 0
indexj = 0
for i in 1:dim1
    for j in 1:dim2
        diff = maximum( mintemp[i,j,:]) - minimum(mintemp[i,j,:])
        if diff>runmax
            runmax = diff
            indexi = i
            indexj = j
        end
    end
end
lines!(mintemp[indexi,indexj,:])
indexi
indexj






minmin = 10^8
maxmin = 0
for i in 1:dim1
    for j in 1:dim2
        tempmax = maximum( mintemp[i,j,:])
        tempmin = minimum(mintemp[i,j,:])
        if tempmax > maxmin
            maxmin = tempmax
        end
        if tempmin < minmin
            minmin = tempmin
        end
    end
end


fit = gevfit(mintemp[89,41,:])
diagnosticplots(fit)


fig, ax, lineplot = heatmap(mintemp[:,:,1])

maximum([1 2; 3 4])

# animation settings
nframes = length(mintemp[1,1,:])
framerate = 20
iterator = range(1, nframes)
crange = minmin:maxmin

#fig = Figure()

function change_function(n)
    heatmap!(ax,mintemp[:,:,n])
    Colorbar(fig[1,2],lineplot)
end
record(change_function, fig, "color_animation.mp4", iterator; framerate = framerate)

current_figure()



#### Open High-res files
dsnew = NCDataset("cesmi6gat31rblc200.cam2.h0.2101-01.nc","r")
print(keys(dsnew))
highres = dsnew["TREFHT"]
heatmap(highres[:,:,1])

ds


####### What the hell did I just download

ds = NCDataset("cesmi6gat31rblc210p05fwf.POP.MOC.nc","r")
dscheck = NCDataset("amoc_200_ppm.nc","r")
maximum(ds["MOC"][1,1,1,2,:])
amoccheck = dscheck["MOC"]
#heatmap(ds["SABV"][:,:,1])
print(ds.attrib["history"])

ds["lat_aux_grid"][70]
ds["lat_aux_grid"][81]
ds["moc_z"][34]
ds["moc_z"][47]

tentativeamoc =[maximum(ds["MOC"][70:81,34:46,1,2,i] + ds["MOC"][70:81,34:46,2,2,i] + ds["MOC"][70:81,34:46,3,2,i]) for i in 1:44160]
ds["MOC"]

lines(tentativeamoc)
tentative_annual_amoc = zeros(3680)
for i in 1:3680
    tentative_annual_amoc[i] = mean(tentativeamoc[(i-1)*12+1:(i-1)*12+12])
end
averageamoc = zeros(368)
for i in 1:368
    averageamoc[i] = mean(tentative_annual_amoc[(i-1)*10+1:(i-1)*10+10])
end
lines(averageamoc)
lines!(amoccheck[:])
current_figure()





tentativeamoc2 = ds["MOC"][70:81,34:46,1,2,:] + ds["MOC"][70:81,34:46,2,2,:] + ds["MOC"][70:81,34:46,3,2,:] 
sizeamoc = size(tentativeamoc2)

tentative_annual_amoc = zeros(sizeamoc[1],sizeamoc[2], Int64(sizeamoc[3]/12))
for i in 1:3680
    tentative_annual_amoc[:,:,i] = mean(tentativeamoc2[:,:,(i-1)*12+1:(i-1)*12+12], dims=3)
end
annual_amoc = [maximum(tentative_annual_amoc[:,:,i]) for i in 1:3680]
averageamoc = zeros(368)
for i in 1:368
    averageamoc[i] = mean(annual_amoc[(i-1)*10+1:(i-1)*10+10])
end
lines(averageamoc)
lines!(amoccheck[:])
current_figure()







#########33333 Loglik ##########33
parameters = ones(18)*0.1
parameters[1] = minimum(-mintemp[elong,elat,:])
parameters[3] = mean(-amoc)
parameters[4] = parameters[2]
parameters[5] = maximum(-mintemp[elong,elat,:])-minimum(-mintemp[elong,elat,:])
parameters[6] = std(-amoc)/10
parameters[7] = std(-mintemp[elong,elat,:])
parameters[9] = parameters[3]
parameters[10] = -parameters[8]
parameters[12] = parameters[6]
parameters[13] = -0.1
parameters[15] = parameters[3]
parameters[16] = -parameters[14]
parameters[18] = parameters[6]
nonlinearloglikelihood(-mintemp[elong,elat,:],-amoc[:],true, false,false,parameters)
#nonlineargevminfit(-mintemp[elong,elat,:],amoc,false, false,false)

fitparam = gradient_descent_for_fit(-mintemp[elong,elat,37:end],-amoc[],true, false,false,0.000005,0.1)
nonlinearloglikelihood(mintemp[elong,elat,:],amoc,false, false,false,fitparam)
fitparam
mufit = mut.(amoc,fitparam[1],fitparam[2],fitparam[3],fitparam[4],fitparam[5],fitparam[6])

lines(-amoc,mufit)


for (i,j) in enumerate(amoc)
    locpar[i] = mut(j,parameters[1],parameters[2],parameters[3],parameters[4],parameters[5],parameters[6])
end
locpar = mut.(-amoc,parameters[1],parameters[2],parameters[3],parameters[4],parameters[5],parameters[6])
lines(-amoc,locpar)
scatter!(-amoc[1:end-36],-mintemp[elong,elat,37:end],color = (:gray,0.5))
current_figure()

scapar = sigmat.(amoc,parameters[7],parameters[8],parameters[9],parameters[10],parameters[11],parameters[12])
lines(amoc,scapar)
lines(scapar)


MarkovChainMMOptimization(-mintemp[elong,elat,:],amoc)





#################

scatter(amoc210H[1:end-36],mtemp210H[37:end],color = (:black,0.5))
scatter!(amoc200[1:end-36],mtemp200[37:end],color = (:gray,0.5))
current_figure()

getlonlat(elong,elat)


################ 
topography = landds["topo"]
topography = vcat(topography[49:96,:],topography[1:48,:])

f = Figure(backgroundcolor = :transparent)
ax = Axis(f[1,1], backgroundcolor = :transparent)
heatmap!(ax,topography, colormap = (:grays))
hidedecorations!(ax)
hidespines!(ax)
f

save("topo_for_plotting.png",f)


########3333 Searching for sea ice

dsnew = NCDataset("cesmi6gat31rblc200_ANN_210912_998911_cice_decclimots.nc","r")
print(keys(dsnew))
highres = dsnew["ice_present"]
heatmap(highres)
heatmap(highres[:,:,100])
dump(dsnew)

seaicedifference = highres[:,:,100]-highres[:,:,1]
seaicedifference = vcat(seaicedifference[51:100,:],seaicedifference[1:50,:])
f = Figure()
ax = Axis(f[1,1])
heatmap!(ax,seaicedifference, colormap = :viridis)
hidedecorations!(ax)
save("Sea ice difference.png",f)


#########3333333 Where is the water 


dsnew = NCDataset("cesmi6gat31rblc200_01_211001_998901_pop_decclimots.nc","r")
print(keys(dsnew))

highres = dsnew["TEMP"]
heatmap(highres[10:30,10:30,1,500])



minmin = 10^8
maxmin = -minmin

dim1 = 100
dim2 = 116



# animation settings
nframes = length(highres[1,1,1,:])
framerate = 20
iterator = range(1, nframes)
#crange = minmin:maxmin



aveheat = zeros(21,21)
for i in 10:30
    for j in 10:30
        aveheat[i-9,j-9]=sum(skipmissing(highres[i,j,1,:]))/nframes
        println(100*((i-10)+(j-9))/21^2," % ")
    end
end
aveheat
replace
for i in 1:788
    
    tempmax = maximum(replace(highres[10:30,10:30,1,i],missing=>0.0) .- aveheat)
    tempmin = minimum(replace(highres[10:30,10:30,1,i],missing=>0.0) .- aveheat)
    try
        if tempmax > maxmin
            maxmin = tempmax
        end
        if tempmin < minmin
            minmin = tempmin
        end
    catch
        continue
    end
    
end


fig = Figure()
fig, ax, lineplot = heatmap(highres[10:30,10:30,1,1] .-aveheat)
crange = minmin:maxmin


function change_function(n)
    heatmap!(ax,highres[10:30,10:30,1,n]-aveheat)
    Colorbar(fig[1,2],lineplot)
end
record(change_function, fig, "temp_sea_animation_zoom.mp4", iterator; framerate = framerate)

current_figure()



highres = dsnew["UVEL"]
heatmap(highres[10:30,10:30,1,500])



minmin = 10^8
maxmin = -minmin

dim1 = 100
dim2 = 116



# animation settings
nframes = length(highres[1,1,1,:])
framerate = 20
iterator = range(1, nframes)
#crange = minmin:maxmin



aveheat = zeros(21,21)
for i in 10:30
    for j in 10:30
        aveheat[i-9,j-9]=sum(skipmissing(highres[i,j,1,:]))/nframes
        println(100*((i-10)+(j-9))/21^2," % ")
    end
end
aveheat

for i in 1:788
    
    tempmax = maximum(replace(highres[10:30,10:30,1,i],missing=>0.0) .- aveheat)
    tempmin = minimum(replace(highres[10:30,10:30,1,i],missing=>0.0) .- aveheat)
    try
        if tempmax > maxmin
            maxmin = tempmax
        end
        if tempmin < minmin
            minmin = tempmin
        end
    catch
        continue
    end
    
end


fig = Figure()
fig, ax, lineplot = heatmap(highres[10:30,10:30,1,1] .-aveheat)
crange = minmin:maxmin


function change_function(n)
    heatmap!(ax,highres[10:30,10:30,1,n]-aveheat)
    Colorbar(fig[1,2],lineplot)
end
record(change_function, fig, "transport_animation_zoom.mp4", iterator; framerate = framerate)

current_figure()




#########3333333 Where is the water South America edition


dsnew = NCDataset("cesmi6gat31rblc200_01_211001_998901_pop_decclimots.nc","r")
print(keys(dsnew))

highres = dsnew["TEMP"]
heatmap(highres[90:100,20:30,1,500])
subsset = highres[90:100,20:30,1,:]

lines(subsset[end-2,5,:])


minmin = 10^8
maxmin = -minmin

dim1 = 100
dim2 = 116



# animation settings
nframes = length(highres[1,1,1,:])
framerate = 20
iterator = range(1, nframes)
#crange = minmin:maxmin



aveheat = zeros(11,11)
for i in 1:11
    for j in 1:11
        aveheat[i,j]=sum(skipmissing(subsset[i,j,:]))/nframes
        println(100*((i-10)+(j-9))/11^2," % ")
    end
end
aveheat
replace
for i in 1:788
    
    tempmax = maximum(replace(subsset[:,:,i],missing=>0.0) .- aveheat)
    tempmin = minimum(replace(subsset[:,:,i],missing=>0.0) .- aveheat)
    try
        if tempmax > maxmin
            maxmin = tempmax
        end
        if tempmin < minmin
            minmin = tempmin
        end
    catch
        continue
    end
    
end


fig = Figure()
fig, ax, lineplot = heatmap(subsset[:,:,1] .-aveheat)
crange = minmin:maxmin


function change_function(n)
    heatmap!(ax,subsset[:,:,n]-aveheat)
    Colorbar(fig[1,2],lineplot)
end
record(change_function, fig, "temp_sea_animation_South_America_zoom.mp4", iterator; framerate = framerate)

current_figure()



highres = dsnew["VVEL"]
#heatmap(highres[10:30,10:30,1,500])
subsset = highres[90:100,20:30,1,:]

minmin = 10^8
maxmin = -minmin

dim1 = 100
dim2 = 116



# animation settings
nframes = length(highres[1,1,1,:])
framerate = 20
iterator = range(1, nframes)
#crange = minmin:maxmin



aveheat = zeros(11,11)
for i in 1:11
    for j in 1:11
        aveheat[i,j]=sum(skipmissing(subsset[i,j,:]))/nframes
        println(100*((i-10)+(j-9))/11^2," % ")
    end
end
aveheat
replace
for i in 1:788
    
    tempmax = maximum(replace(subsset[:,:,i],missing=>0.0) .- aveheat)
    tempmin = minimum(replace(subsset[:,:,i],missing=>0.0) .- aveheat)
    try
        if tempmax > maxmin
            maxmin = tempmax
        end
        if tempmin < minmin
            minmin = tempmin
        end
    catch
        continue
    end
    
end


fig = Figure()
fig, ax, lineplot = heatmap(subsset[:,:,1] .-aveheat)
crange = minmin:maxmin


function change_function(n)
    heatmap!(ax,subsset[:,:,n]-aveheat)
    Colorbar(fig[1,2],lineplot)
end
record(change_function, fig, "transport_sea_animation_South_America_zoom.mp4", iterator; framerate = framerate)

lines(subsset[end-2,5,:])

######### Can we show currents?


meridional = vcat(dsnew["VVEL"][51:100,:,1,:],dsnew["VVEL"][1:50,:,1,:])
zonal = vcat(dsnew["UVEL"][51:100,:,1,:],dsnew["UVEL"][1:50,:,1,:])



subzonal = zonal[40:80,1:50,:]
submeridional = meridional[40:80,1:50,:]


strength = replace(vec(sqrt.(subzonal[:,:,1] .^ 2 .+ submeridional[:,:,1] .^ 2)), missing=>0.0)


nframes = length(subzonal[1,1,:])
framerate = 20
iterator = range(1, nframes)


#fig = Figure()
strength = replace(vec(sqrt.(subzonal[:,:,1] .^ 2 .+ submeridional[:,:,1] .^ 2)), missing=>0.0)

fig, ax, lineplot = arrows2d(40:80,1:50,subzonal[:,:,1],submeridional[:,:,1],lengthscale = 0.1, color = strength)
#crange = minmin:maxmin


function change_function(n)
    empty!(content(fig[1,1]))
    
    strength = replace(vec(sqrt.(subzonal[:,:,n] .^ 2 .+ submeridional[:,:,n] .^ 2)), missing=>0.0)
    
    arrows2d!(ax,40:80,1:50,subzonal[:,:,n],submeridional[:,:,n],lengthscale = 0.1, color = strength)


    #Colorbar(fig[1,2],lineplot)
    return fig
end
record(change_function, fig, "currents_animation.mp4", iterator; framerate = framerate)









#########33333333 Checking distributions
tempdata = mintemp[90,40,:]
amocdata= amoc
lags = -200:200
ccor = crosscor(amoc,tempdata,lags)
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



minfitplot(sortmin[end-500:end,2])


#########33333333 Checking distributions
getlonlat(89,40)
tempdata = mintemp[89,40,:]
amocdata= amoc
lags = -200:200
ccor = crosscor(amoc,tempdata,lags)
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



fig = minfitplot(sortmin[end-250:end,2])
save("fat_tail_interstadial_2.png",fig)
fig = minfitplot(sortmin[1:250,2])
save("fat_tail_stadial_2.png",fig)

iteratelength = trunc(Int32,length(sortmin[:,1])/300)
mus = zeros(iteratelength,3)
sigmas = zeros(iteratelength,3)
xis = zeros(iteratelength,3)
amocx = zeros(iteratelength)

for i in 1:iteratelength
    try
        fit = gevminfit(sortmin[end-i*300:end-(i-1)*300,2])
        intervals  = cintmin(fit,false,0.99)
        amocx[i] = mean(sortmin[end-i*300:end-(i-1)*300,1])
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

   
fig = Figure(size = (500,1200))
ax1 = Axis(fig[1,1], xlabel = "AMOC strenght (Sv)", ylabel= "Location parameter μ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
ax2 = Axis(fig[1,1])
ax3 = Axis(fig[2,1], xlabel = "AMOC strenght (Sv)", ylabel= "Scale parameter σ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
ax4 = Axis(fig[2,1])
ax5 = Axis(fig[3,1], xlabel = "AMOC strenght (Sv)", ylabel= "Shape parameter ξ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
ax6 = Axis(fig[3,1])
linkxaxes!(ax1,ax2)
hidedecorations!(ax2)
linkxaxes!(ax3,ax4)
hidedecorations!(ax4)
linkxaxes!(ax5,ax6)
hidedecorations!(ax6)
lines!(ax1,amocx,mus[:,1],color = :red)
band!(ax1,amocx,mus[:,2],mus[:,3], color = (:blue,0.3))

lines!(ax3,amocx,sigmas[:,1],color = :red)
band!(ax3,amocx,sigmas[:,2],sigmas[:,3], color = (:blue,0.3))

lines!(ax5,amocx,xis[:,1],color = :red)
band!(ax5,amocx,xis[:,2],xis[:,3], color = (:blue,0.3))

if lag < 0      
    scatter!(ax2,amocdata[1-lag:end],tempdata[1:lag+end],color=(:black,0.05), markersize = 5)
    scatter!(ax4,amocdata[1-lag:end],tempdata[1:lag+end],color=(:black,0.05), markersize = 5)
    scatter!(ax6,amocdata[1-lag:end],tempdata[1:lag+end],color=(:black,0.05), markersize = 5)
elseif lag > 0
    scatter!(ax2,amocdata[1:end-lag],tempdata[lag+1:end],color=(:black,0.05), markersize = 5)
    scatter!(ax4,amocdata[1:end-lag],tempdata[lag+1:end],color=(:black,0.05), markersize = 5)
    scatter!(ax6,amocdata[1:end-lag],tempdata[lag+1:end],color=(:black,0.05), markersize = 5)
else
    scatter!(ax2,amocdata,tempdata,color=(:black,0.05), markersize = 5)
    scatter!(ax4,amocdata,tempdata,color=(:black,0.05), markersize = 5)
    scatter!(ax6,amocdata,tempdata,color=(:black,0.05), markersize = 5)
end

fig


xitailsplot(amocdata,tempdata,250, 12,23.5)
save("fat_tail_check_2.png",current_figure())









##### Checking the stad to interstad division
len
lines(amoc)
transitions = get_states_partition(amoc200,15,25)
lines(amoc[1:transitions[1][1][1]-1])
transitions = ([(992,1040),(3519,3569),(5817,5858)],[(1632,1732),(4137,4237),(6463,6563)])
transitions2 = ([(962,1040),(3504,3569),(5803,5858)],[(1632,1732),(4137,4237),(6463,6563)])


lags = -200:200
ccor = crosscor(amoc,mintemp[90,40,:],lags)
corrmax = findmax(ccor)
if corrmax[1]<0
    lagindex = findmin(ccor)[2]
else
    lagindex = corrmax[2]
end

lag = lags[lagindex]

division_plotting(amoc200,mintemp[89,40,:],mintemp[12,13,:],transitions2)
division_plotting(amoc,mintemp[89,40,:],mintemp[11,34,:],12,23.8)

save("division_provisional.png", current_figure())

##
parameter_density_plotting_2(amoc,mintemp[90,40,:],250,12,23.5)


# Manual division

##
####### Figure for different CO2 levels


dsnew = NCDataset("lowres_data/cesmi6gat31rblc230i_ANN_210912_998911_pop_decclimots.nc","r")

print(keys(dsnew))

highres = dsnew["MOC"]
highres = dsnew["lon"]
highres = dsnew["lat"]
highres = dsnew["time"]
amoc_low = amocice_annual(dsnew["MOC"][:,:,:,2,:])
lines(amoc_low)

ds = NCDataset("lowres_data/amoc230.nc","c")

# Define the dimension "lon" and "lat" and "time"
defDim(ds,"lon",96)
defDim(ds,"lat",48)
defDim(ds,"time",788)
defDim(ds,"fake",1)

# Define a global attribute
ds.attrib["title"] = "Temp 240 CO2 run"
ds.attrib["title"] = "AMOC 230 CO2 run"

# Define the variables temperature
v = defVar(ds,"TSMN",Float32,("lon","lat","time"))
v = defVar(ds,"AMOC",Float32,("fake","time"))

# write a the complete data set
v[:,:,:] = dsnew["TSMN"][:,:,:]
v[:,:] = amoc_low[:]

# write attributes
v.attrib["units"] = "degree Kelvin"
v.attrib["units"] = "Sv"
close(ds)

ds = NCDataset("lowres_data/tempmin240.nc","r")
ds = NCDataset("lowres_data/amoc230.nc","r")
lines(ds["AMOC"][1,:])
lines(ds["TSMN"][90,40,:])
lines(amoc_low)

#### Now plot it

dst1 = NCDataset("lowres_data/tempmin170.nc","r")
dsa1 = NCDataset("lowres_data/amoc170.nc","r")
dst2 = NCDataset("lowres_data/tempmin185.nc","r")
dsa2 = NCDataset("lowres_data/amoc185.nc","r")
dst3 = NCDataset("lowres_data/tempmin200.nc","r")
dsa3 = NCDataset("lowres_data/amoc200.nc","r")
dst4 = NCDataset("lowres_data/tempmin220.nc","r")
dsa4 = NCDataset("lowres_data/amoc220.nc","r")
dst5 = NCDataset("lowres_data/tempmin230.nc","r")
dsa5 = NCDataset("lowres_data/amoc230.nc","r")
dst6 = NCDataset("lowres_data/tempmin240.nc","r")
dsa6 = NCDataset("lowres_data/amoc240.nc","r")

trylon = 89
trylat  = 40

fig = Figure(size = (800,500))
ax = Axis(fig[1,1], xlabel = "AMOC strenght (Sv)", ylabel= "Temperature Minima (K)",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
scatter!(ax, dsa1["AMOC"][1,:],dst1["TSMN"][trylon,trylat,:],markersize = 5)
scatter!(ax, dsa2["AMOC"][1,:],dst2["TSMN"][trylon,trylat,:],markersize = 5)
scatter!(ax, dsa3["AMOC"][1,:],dst3["TSMN"][trylon,trylat,:],markersize = 5)
scatter!(ax, dsa4["AMOC"][1,:],dst4["TSMN"][trylon,trylat,:],markersize = 5)
scatter!(ax, dsa5["AMOC"][1,:],dst5["TSMN"][trylon,trylat,:],markersize = 5)
scatter!(ax, dsa6["AMOC"][1,:],dst6["TSMN"][trylon,trylat,:],markersize = 5)
labels = [L"170 ppm CO$_2$ run",L"185 ppm CO$_2$ run",L"200 ppm CO$_2$ run",L"220 ppm CO$_2$ run",L"230 ppm CO$_2$ run",L"240 ppm CO$_2$ run"]
elements = [PolyElement(polycolor = Makie.wong_colors()[i]) for i in 1:6]
#title = "Colour code"

Legend(fig[1,2], elements, labels)
fig
save("Stadial_and_interstadial_different_runs.png",fig)
# Try average of all locations?

ave1 = [mean(dst1["TSMN"][:,:,i]) for i in 1:788]
ave2 = [mean(dst2["TSMN"][:,:,i]) for i in 1:788]
ave3 = [mean(dst3["TSMN"][:,:,i]) for i in 1:788]
ave4 = [mean(dst4["TSMN"][:,:,i]) for i in 1:788]
ave5 = [mean(dst5["TSMN"][:,:,i]) for i in 1:788]
ave6 = [mean(dst6["TSMN"][:,:,i]) for i in 1:788]

fig = Figure(size = (800,500))
ax = Axis(fig[1,1], xlabel = "AMOC strenght (Sv)", ylabel= "Temperature Minima (K)",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
scatter!(ax, dsa1["AMOC"][1,:],ave1,markersize = 5)
scatter!(ax, dsa2["AMOC"][1,:],ave2,markersize = 5)
scatter!(ax, dsa3["AMOC"][1,:],ave3,markersize = 5)
scatter!(ax, dsa4["AMOC"][1,:],ave4,markersize = 5)
scatter!(ax, dsa5["AMOC"][1,:],ave5,markersize = 5)
scatter!(ax, dsa6["AMOC"][1,:],ave6,markersize = 5)
labels = [L"170 ppm CO$_2$ run",L"185 ppm CO$_2$ run",L"200 ppm CO$_2$ run",L"220 ppm CO$_2$ run",L"230 ppm CO$_2$ run",L"240 ppm CO$_2$ run"]
elements = [PolyElement(polycolor = Makie.wong_colors()[i]) for i in 1:6]
#title = "Colour code"

Legend(fig[1,2], elements, labels)
fig
save("Stadial_and_interstadial_different_runs_averaged_minima.png",fig)
##



modelresult = fullpairwisegevmintest(mintemp[90,40,:],amoc,0.001)
modelresult.model
dump(modelresult)
fieldnames(typeof(modelresult.model.location.fun.X.contents))
modelresult.model.logscale
location(modelresult)
scale(modelresult)
shape(modelresult)
lines(amoc,-location(modelresult))
locdata = modelresult.model.location.covariate[1].value
scaledata = modelresult.model.logscale.covariate[1].value

length(modelresult.model.shape.covariate)



### Test divide divide_series



amoccut,tempcut = divide_series(amoc,mintemp[90,40,:],0,12,23.5)

scatter(amoccut,tempcut)
scatter(amoc,mintemp[90,40,:])