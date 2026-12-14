using NCDatasets, CairoMakie, Extremes, DataFrames, Distributions,StatsBase

ds = NCDataset("tempmin200CO2.nc","r")
amocds1 = NCDataset("cesmi6gat31rblc200.pop.MOC.nc","r")
amoc1 = amocds1["MOC"][:,:,:,2,:]
amocds2 = NCDataset("half_amoc200CO2.nc","r")
amoc2 = amocds2["MOC"]

amoc = vcat(amocice(amoc1),amocice(amoc2))

landds = NCDataset("cesmi6gat31rblc200_02_211002_998902_clm2_decclimots.nc","r")
print(keys(landds))

heatmap(landds["topo"])

mintemp = ds["TSMN"]

dim1 = 96
dim2 = 48
len =  length(mintemp[1,1,:])
timeaxis = 10:10:7880

elong = 90
elat = 40



function amocmodelstep(x,dt,x1,x2,tau1,tau2,sigma1,sigma2,t1,t2,flag)
    if flag && (x > t1)
        dx = -(x-x1)/tau1*dt + sigma1*dt*randn()
    elseif !flag && (x < t2)
        dx = -(x-x2)/tau2*dt + sigma2*dt*randn()
    elseif flag && (x < t1)
        dx = -(x+10)/tau1*dt + sigma1*dt*randn()
    else
        dx = -(x-80)/tau1*dt + sigma1*dt*randn()
    end
    return x + dx
end

nsteps = 8000
trialtr = ones(nsteps)*10

flag = true
for i in 2:nsteps
    trialtr[i] = amocmodelstep(trialtr[i-1],0.01,20,16,3,5,0,0,21,15,flag)
    if trialtr[i] < 8
        flag = false
    elseif trialtr[i] > 32
        flag = true
    end
end


lines(amoc)
lines!(trialtr)
current_figure()



### Tipping from cold to warm 993-1130, 3503-3548,5815-5873,

### Tipping from warm to cold 1630-1700, 4119-4295, 6463-6771,

lines(amoc[1800:3503])
point,score = expfitamoc(amoc[1800:3503],amoc[1800])


curve = fittingODE(amoc[1800:3503],point,amoc[1800])
lines!(curve)
current_figure()

bpoints =[993,1130,1630,1700,3503,3548,4119,4295,5815,5873,6463,6771]
#bestpoints = fitbreakingpointsamoc(amoc,bpoints,90)
bestpoints = [962,1095,1613,1745,3479,3548,4089,4329,5791,5859,6481,6799]

fit1,score = expfitamoc(amoc[1:bestpoints[1]],amoc[1])
amocfit = fittingODE(amoc[1:bestpoints[1]],fit1,[amoc[1]])
for i in 1:11
    fit1,score = expfitamoc(amoc[bestpoints[i]:bestpoints[i+1]],amocfit[end])
    append!(amocfit, fittingODE(amoc[bestpoints[i]:bestpoints[i+1]],fit1,amocfit[end]))
end
fit1,score = expfitamoc(amoc[bestpoints[12]:end],amocfit[end])
append!(amocfit, fittingODE(amoc[bestpoints[12]:end],fit1,amocfit[end]))

for i in bestpoints
    deleteat!(amocfit,i)
end


lines(amoc,color = (:blue,0.3))
lines!(amocfit,color = :red )
current_figure()


amocfit[962:963]
### Noise

fig = Figure(size = (800,300))
ax = Axis(fig[1,1])
ax2 = Axis(fig[1,2])
linkyaxes!(ax,ax2)
lines!(ax,amoc-amocfit)
density!(ax2,amoc-amocfit, direction = :y, npoints = 5000)
current_figure()

#=
fig = Figure(size = (800,300))
ax = Axis(fig[1,1])
ax2 = Axis(fig[1,2])
linkyaxes!(ax,ax2)
lines!(ax,amoc[1:end-1]-amoc[2:end])
density!(ax2,amoc[1:end-1]-amoc[2:end], direction = :y, npoints = 5000)
current_figure()

=#

noisefit = amoc-amocfit



normalfit = Normal(mean(noisefit),std(noisefit))
density(noisefit)
lines!(range(-7,7,100),pdf(normalfit,range(-7,7,100)))
current_figure()



noisefit2 = amoc[1:end-1]-amoc[2:end]
normalfit2 = Normal(mean(noisefit2),std(noisefit2))
density(noisefit2)
lines!(range(-5,5,100),pdf(normalfit2,range(-5,5,100)))
current_figure()