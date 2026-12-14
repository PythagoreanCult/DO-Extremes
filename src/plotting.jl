"""
    planetplot(xaxis,yaxis,heatdata,stationary,topography,titlestring) -> fig
This function plots the value of the nonstationary parameters given by heatdata,
with crosses in the points with the distributions are stationary, given by stationary,
a mask for topography in the latitude and longitude axis given by xaxis and yaxis.
The title of the plot is given by the string titlestring.
"""
function planetplot(xaxis,yaxis,heatdata,stationary,topography,titlestring, colour,colorlabel; subtitlestring = nothing)
    xaxis = xaxis .- 180
    heatdata = vcat(heatdata[49:96,:],heatdata[1:48,:])
    topography = vcat(topography[49:96,:],topography[1:48,:])
    stationary = vcat(stationary[49:96,:],stationary[1:48,:])
    heatlimits = extrema(heatdata[.! isnan.(heatdata)])

    fig = Figure()
    ax = Axis(fig[1,1],xticks = (-180:59.3:176.25,["180°W","120°W", "60°W", "0°", "60°E", "120°E", "180°E"]), yticks = (-60:30:60,["60°S", "30°S", "0°", "30°N", "60°N"]),title = titlestring, titlesize = 20)#, subtitle = subtitlestring)
    heatmap!(ax,xaxis,yaxis,heatdata, colormap = colour)
    #heatmap!(ax,xaxis,yaxis,stationary, colormap = :grays,colorrange = heatlimits)
    for i in 1:dim1
        for j in 1:dim2
            if stationary[i,j] == 0.0
                scatter!(ax,xaxis[i],yaxis[j], color = :black, marker = 'x',markersize = 15)
            end
        end
    end
    heatmap!(ax,xaxis, yaxis, topography,colormap = (:grays,0.5))
    Colorbar(fig[1,2],colorrange = heatlimits, colormap = colour,label = colorlabel)
    return current_figure()
end


"""
    density_plotting_200(amocdata,tempdata) -> fig
This function plots the value of the temperatures stored in tempdata against the AMOC
strength given in amocdata. The two data series are lag-corrected up to a 401 year window, 
running from -200 to 200. The data points are in blue if they belong to the stadial and in 
red if they belong to the interstadial. Note that in this version the transition dates are
hardcoded and the division has been made by visual inspection.
"""
function density_plotting_200(amocdata,tempdata)
    
    lags = -200:200
    ccor = crosscor(amocdata,tempdata,lags)
    corrmax = findmax(ccor)
    if corrmax[1]<0
        lagindex = findmin(ccor)[2]
    else
        lagindex = corrmax[2]
    end
    
    lag = lags[lagindex]

    
    f = Figure()
    ax = Axis(f[1,1], xlabel = "AMOC strength (Sv)", ylabel= "Minimum Annual Temperature (K)",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    
    if lag < 0
        scatter!(ax,amocdata[1-lag:1040-lag],tempdata[1:1040],color=:blue, markersize = 5)
        scatter!(ax,amocdata[1040-lag:1732-lag],tempdata[1040:1732], color = :red,markersize = 5)
        scatter!(ax,amocdata[1732-lag:3569-lag],tempdata[1732:3569],color=:blue,markersize = 5)
        scatter!(ax,amocdata[3569-lag:4237-lag],tempdata[3569:4237], color = :red,markersize = 5)
        scatter!(ax,amocdata[4237-lag:5858-lag],tempdata[4237:5858],color=:blue,markersize = 5)
        scatter!(ax,amocdata[5858-lag:6563-lag],tempdata[5858:6563], color = :red,markersize = 5)
        scatter!(ax,amocdata[6563-lag:end],tempdata[6563:end+lag],color=:blue,markersize = 5)
    elseif lag > 0
        scatter!(ax,amocdata[1:1040-lag],tempdata[lag+1:1040],color=:blue, markersize = 5)
        scatter!(ax,amocdata[1040-lag:1732-lag],tempdata[1040:1732], color = :red,markersize = 5)
        scatter!(ax,amocdata[1732-lag:3569-lag],tempdata[1732:3569],color=:blue,markersize = 5)
        scatter!(ax,amocdata[3569-lag:4237-lag],tempdata[3569:4237], color = :red,markersize = 5)
        scatter!(ax,amocdata[4237-lag:5858-lag],tempdata[4237:5858],color=:blue,markersize = 5)
        scatter!(ax,amocdata[5858-lag:6563-lag],tempdata[5858:6563], color = :red,markersize = 5)
        scatter!(ax,amocdata[6563-lag:end-lag],tempdata[6563:end],color=:blue,markersize = 5)
    else
        scatter!(ax,amocdata[1:1040],tempdata[1:1040],color=:blue, markersize = 5)
        scatter!(ax,amocdata[1040:1732],tempdata[1040:1732], color = :red,markersize = 5)
        scatter!(ax,amocdata[1732:3569],tempdata[1732:3569],color=:blue,markersize = 5)
        scatter!(ax,amocdata[3569:4237],tempdata[3569:4237], color = :red,markersize = 5)
        scatter!(ax,amocdata[4237:5858],tempdata[4237:5858],color=:blue,markersize = 5)
        scatter!(ax,amocdata[5858:6563],tempdata[5858:6563], color = :red,markersize = 5)
        scatter!(ax,amocdata[6563:end],tempdata[6563:end],color=:blue,markersize = 5)
    end

    return f    
end

"""
    density_plotting_200(amocdata,tempdata,lag) -> fig
This function plots the value of the temperatures stored in tempdata against the AMOC
strength given in amocdata. The two data series are lag-corrected by the lag parameter.
The data points are in blue if they belong to the stadial and in red if they belong to 
the interstadial. Note that in this version the transition dates are
hardcoded and the division has been made by visual inspection.
"""
function density_plotting_200(amocdata,tempdata,lag)
        
    f = Figure()
    ax = Axis(f[1,1], xlabel = "AMOC strength (Sv)", ylabel= "Minimum Annual Temperature (K)",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    
    if lag < 0
        scatter!(ax,amocdata[1-lag:1040-lag],tempdata[1:1040],color=:blue, markersize = 5)
        scatter!(ax,amocdata[1040-lag:1732-lag],tempdata[1040:1732], color = :red,markersize = 5)
        scatter!(ax,amocdata[1732-lag:3569-lag],tempdata[1732:3569],color=:blue,markersize = 5)
        scatter!(ax,amocdata[3569-lag:4237-lag],tempdata[3569:4237], color = :red,markersize = 5)
        scatter!(ax,amocdata[4237-lag:5858-lag],tempdata[4237:5858],color=:blue,markersize = 5)
        scatter!(ax,amocdata[5858-lag:6563-lag],tempdata[5858:6563], color = :red,markersize = 5)
        scatter!(ax,amocdata[6563-lag:end],tempdata[6563:end+lag],color=:blue,markersize = 5)
    elseif lag > 0
        scatter!(ax,amocdata[1:1040-lag],tempdata[lag+1:1040],color=:blue, markersize = 5)
        scatter!(ax,amocdata[1040-lag:1732-lag],tempdata[1040:1732], color = :red,markersize = 5)
        scatter!(ax,amocdata[1732-lag:3569-lag],tempdata[1732:3569],color=:blue,markersize = 5)
        scatter!(ax,amocdata[3569-lag:4237-lag],tempdata[3569:4237], color = :red,markersize = 5)
        scatter!(ax,amocdata[4237-lag:5858-lag],tempdata[4237:5858],color=:blue,markersize = 5)
        scatter!(ax,amocdata[5858-lag:6563-lag],tempdata[5858:6563], color = :red,markersize = 5)
        scatter!(ax,amocdata[6563-lag:end-lag],tempdata[6563:end],color=:blue,markersize = 5)
    else
        scatter!(ax,amocdata[1:1040],tempdata[1:1040],color=:blue, markersize = 5)
        scatter!(ax,amocdata[1040:1732],tempdata[1040:1732], color = :red,markersize = 5)
        scatter!(ax,amocdata[1732:3569],tempdata[1732:3569],color=:blue,markersize = 5)
        scatter!(ax,amocdata[3569:4237],tempdata[3569:4237], color = :red,markersize = 5)
        scatter!(ax,amocdata[4237:5858],tempdata[4237:5858],color=:blue,markersize = 5)
        scatter!(ax,amocdata[5858:6563],tempdata[5858:6563], color = :red,markersize = 5)
        scatter!(ax,amocdata[6563:end],tempdata[6563:end],color=:blue,markersize = 5)
    end

    return f    
end



"""
    parameter_density_plotting(amocdata, tempdata, window) -> fig
This function plots the value of the parameters of a GEV distribution fitted on a window of 
AMOC strength. The temperature data are ordered according to their associated AMOC strength 
(lag corrected between -200 to 200 years), then a sliding window of width window is used
to select the data points over which a GEV fit is performed. The data points are plotted in 
black in the background, the best fit (maximum likelihood) plotted as a solid red line and a 99%
bidirectional confidence interval in blue.
"""
function parameter_density_plotting(amocdata, tempdata, window)

    amocx,mus,sigmas,xis,lag = get_amoc_parameters(amocdata,tempdata,window)

    
    fig = Figure(size = (500,1200))
    ax1 = Axis(fig[1,1], xlabel = "AMOC strength (Sv)", ylabel= "Location parameter μ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax2 = Axis(fig[1,1])
    ax3 = Axis(fig[2,1], xlabel = "AMOC strength (Sv)", ylabel= "Scale parameter σ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax4 = Axis(fig[2,1])
    ax5 = Axis(fig[3,1], xlabel = "AMOC strength (Sv)", ylabel= "Shape parameter ξ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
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


    return fig
end

"""
    parameter_density_plotting(amocdata, tempdata, window,downthres,upthres) -> fig
This function plots the value of the parameters of a GEV distribution fitted on a window of 
AMOC strength. The temperature data are ordered according to their associated AMOC strength 
(lag corrected between -200 to 200 years), then a sliding window of width window is used
to select the data points over which a GEV fit is performed. The sliding window will avoid the 
points that are considered in between states, see function get_states_partition for an explanation.
The arguments downthres and upthresh are passed to get_states_partition. The data points are 
plotted in black in the background, the best fit (maximum likelihood) plotted as a solid red
 line and a 99% bidirectional confidence interval in blue.
"""
function parameter_density_plotting_2(amocdata, tempdata, window,downthres,upthres)

    
    lags = -200:200
    ccor = crosscor(amocdata,tempdata,lags)
    corrmax = findmax(ccor)
    if corrmax[1]<0
        lagindex = findmin(ccor)[2]
    else
        lagindex = corrmax[2]
    end
    
    lag = lags[lagindex]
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

    
    fig = Figure(size = (500,1200))
    ax1 = Axis(fig[1,1], xlabel = "AMOC strength (Sv)", ylabel= "Location parameter μ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax2 = Axis(fig[1,1])
    ax3 = Axis(fig[2,1], xlabel = "AMOC strength (Sv)", ylabel= "Scale parameter σ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax4 = Axis(fig[2,1])
    ax5 = Axis(fig[3,1], xlabel = "AMOC strength (Sv)", ylabel= "Shape parameter ξ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax6 = Axis(fig[3,1])
    linkxaxes!(ax1,ax2)
    hidedecorations!(ax2)
    linkxaxes!(ax3,ax4)
    hidedecorations!(ax4)
    linkxaxes!(ax5,ax6)
    hidedecorations!(ax6)
    lines!(ax1,amocxstadial,musstadial[:,1],color = :red)
    lines!(ax1,amocxinter,musinter[:,1],color = :red)
    band!(ax1,amocxstadial,musstadial[:,2],musstadial[:,3], color = (:blue,0.3))
    band!(ax1,amocxinter,musinter[:,2],musinter[:,3], color = (:blue,0.3))
    
    lines!(ax3,amocxstadial,sigmasstadial[:,1],color = :red)
    lines!(ax3,amocxinter,sigmasinter[:,1],color = :red)
    band!(ax3,amocxstadial,sigmasstadial[:,2],sigmasstadial[:,3], color = (:blue,0.3))
    band!(ax3,amocxinter,sigmasinter[:,2],sigmasinter[:,3], color = (:blue,0.3))
    
    lines!(ax5,amocxstadial,xisstadial[:,1],color = :red)
    lines!(ax5,amocxinter,xisinter[:,1],color = :red)

    band!(ax5,amocxstadial,xisstadial[:,2],xisstadial[:,3], color = (:blue,0.3))
    band!(ax5,amocxinter,xisinter[:,2],xisinter[:,3], color = (:blue,0.3))
    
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


    return fig
end


"""
    parameter_density_plotting(amocdata, tempdata, window,downthres,upthres) -> fig
This function plots the value of the parameters of a GEV distribution fitted on a window of 
AMOC strength. The temperature data are ordered according to their associated AMOC strength 
(lag corrected by lag argument), then a sliding window of width window is used
to select the data points over which a GEV fit is performed. The sliding window will avoid the 
points that are considered in between states, see function get_states_partition for an explanation.
The arguments downthres and upthresh are passed to get_states_partition. The data points are 
plotted in black in the background, the best fit (maximum likelihood) plotted as a solid red
 line and a 99% bidirectional confidence interval in blue.
"""
function parameter_density_plotting_2(amocdata, tempdata, window,downthres,upthres, lag)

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

    
    fig = Figure(size = (500,1200))
    ax1 = Axis(fig[1,1], xlabel = "AMOC strength (Sv)", ylabel= "Location parameter μ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax2 = Axis(fig[1,1])
    ax3 = Axis(fig[2,1], xlabel = "AMOC strength (Sv)", ylabel= "Scale parameter σ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax4 = Axis(fig[2,1])
    ax5 = Axis(fig[3,1], xlabel = "AMOC strength (Sv)", ylabel= "Shape parameter ξ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax6 = Axis(fig[3,1])
    linkxaxes!(ax1,ax2)
    hidedecorations!(ax2)
    linkxaxes!(ax3,ax4)
    hidedecorations!(ax4)
    linkxaxes!(ax5,ax6)
    hidedecorations!(ax6)
    lines!(ax1,amocxstadial,musstadial[:,1],color = :red)
    lines!(ax1,amocxinter,musinter[:,1],color = :red)
    band!(ax1,amocxstadial,musstadial[:,2],musstadial[:,3], color = (:blue,0.3))
    band!(ax1,amocxinter,musinter[:,2],musinter[:,3], color = (:blue,0.3))
    
    lines!(ax3,amocxstadial,sigmasstadial[:,1],color = :red)
    lines!(ax3,amocxinter,sigmasinter[:,1],color = :red)
    band!(ax3,amocxstadial,sigmasstadial[:,2],sigmasstadial[:,3], color = (:blue,0.3))
    band!(ax3,amocxinter,sigmasinter[:,2],sigmasinter[:,3], color = (:blue,0.3))
    
    lines!(ax5,amocxstadial,xisstadial[:,1],color = :red)
    lines!(ax5,amocxinter,xisinter[:,1],color = :red)

    band!(ax5,amocxstadial,xisstadial[:,2],xisstadial[:,3], color = (:blue,0.3))
    band!(ax5,amocxinter,xisinter[:,2],xisinter[:,3], color = (:blue,0.3))
    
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


    return fig
end


"""
    parameter_density_plotting(amocdata, tempdata, window) -> fig
This function plots the value of the parameters of a GEV distribution fitted on a window of 
AMOC strength. The temperature data are ordered according to their associated AMOC strength 
(lag corrected by lag argument), then a sliding window of width window is used
to select the data points over which a GEV fit is performed. The data points are plotted in 
black in the background, the best fit (maximum likelihood) plotted as a solid red line and a 99%
bidirectional confidence interval in blue.
"""
function parameter_density_plotting(amocdata, tempdata, window, lag)

    amocx,mus,sigmas,xis = get_amoc_parameters(amocdata,tempdata,window,lag)

    
    fig = Figure(size = (500,1200))
    ax1 = Axis(fig[1,1], xlabel = "AMOC strength (Sv)", ylabel= "Location parameter μ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax2 = Axis(fig[1,1])
    ax3 = Axis(fig[2,1], xlabel = "AMOC strength (Sv)", ylabel= "Scale parameter σ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax4 = Axis(fig[2,1])
    ax5 = Axis(fig[3,1], xlabel = "AMOC strength (Sv)", ylabel= "Shape parameter ξ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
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


    return fig
end


#=
function early_warning_plot(data,sel_interval,window,datalabel)

    rolvar = rolling_variance(data,window)
    rolautocorr = rolling_autocor(data,window)
    rolinterval = sel_interval
    interval = rolinterval .+ window
    fig = Figure(size = (400,1200))
    ax1 = Axis(fig[1,1],xlabel = "Time", ylabel = datalabel,xlabelsize = 20,ylabelsize = 20 ,xticklabelsize = 20,yticklabelsize = 20)
    ax2 = Axis(fig[2,1],xlabel = "Time", ylabel = "Variance",xlabelsize = 20,ylabelsize = 20 ,xticklabelsize = 20,yticklabelsize = 20)
    ax3 = Axis(fig[3,1],xlabel = "Time", ylabel = "Autocorrelation",xlabelsize = 20,ylabelsize = 20 ,xticklabelsize = 20,yticklabelsize = 20)
    linkxaxes!(ax1,ax2)
    linkxaxes!(ax1,ax3)
    lines!(ax1,data[interval])
    lines!(ax2,rolvar[rolinterval])
    lines!(ax3,rolautocorr[rolinterval])

    return fig
end




function early_warning_add_plot(data,sel_interval,window,datalabel,fig)

    rolvar = rolling_variance(data,window)
    rolautocorr = rolling_autocor(data,window)
    rolinterval = sel_interval
    interval = rolinterval .+ window
    
    ax1 = content(fig[1,1])
    ax2 = content(fig[2,1])
    ax3 = content(fig[3,1])
    lines!(ax1,data[interval])
    lines!(ax2,rolvar[rolinterval])
    lines!(ax3,rolautocorr[rolinterval])

    return fig
end

function fat_tail_plotting(xaxis, yaxis,xifat, topography)

    xaxis = xaxis .- 180
    topography = vcat(topography[49:96,:],topography[1:48,:])
    xifat = vcat(xifat[49:96,:,:,:],xifat[1:48,:,:,:])
    mycolors = cgrad(:bluesreds,7; categorical = true)
    fig = Figure()
    ax = Axis(fig[1,1],xticks = (-180:59.3:176.25,["180°W","120°W", "60°W", "0°", "60°E", "120°E", "180°E"]), yticks = (-60:30:60,["60°S", "30°S", "0°", "30°N", "60°N"]))#,title = titlestring, titlesize = 20), subtitle = subtitlestring)

    heatmap!(ax,xaxis, yaxis, topography,colormap = (:grays,0.5))

    for j in [3,1,2]
        xifatindex = findall(x->x>1/2,xisfat[:,:,1,j])
        if j ==1
            mycolor = mycolors[2]
            legendlab = "Most probably a fat tail"
        elseif j == 2
            mycolor = mycolors[1]
            legendlab = "99% confidence of a fat tail"
        else
            mycolor = mycolors[3]
            legendlab = "99% confidence that a fat tail cannot be discarded"

        end
        for i in 1:length(xifatindex)
            xilong = xaxis[xifatindex[i][1]] -180
            xilat = yaxis[xifatindex[i][2]]
            #scatter!(ax,xilong,xilat, color = mycolor, marker = 'x',markersize = 15)
            auxheat = zeros(length(xaxis),length(yaxis))
            auxheat[xifatindex[i][1],xifatindex[i][2]] = 1.0
            heatmap!(ax,auxheat, colormap = mycolor)
        end
    end
    
    for j in [3,1,2]
        xifatindex = findall(x->x>1/2,xisfat[:,:,2,j])
        if j ==1
            mycolor = mycolors[6]
        elseif j == 2
            mycolor = mycolors[7]
        else
            mycolor = mycolors[5]
        end
        for i in 1:length(xifatindex)
            xilong = xaxis[xifatindex[i][1]]-180
            xilat = yaxis[xifatindex[i][2]]
            #scatter!(ax,xilong,xilat, color = mycolor, marker = 'x',markersize = 15)
            auxheat = zeros(length(xaxis),length(yaxis))
            auxheat[xifatindex[i][1],xifatindex[i][2]] = 1.0
            heatmap!(ax,auxheat, colormap = mycolor)
        end
    end

    return fig
end

=#


"""
    fat_tail_plotting2(xaxis, yaxis,xifat, topography) -> fig
This function plots the locations in which the GEV distribution is fat tailed (ξ > 1/2) either 
in the stadial (blue) or the interstadial. The data points are plotted in the longitude x latitude
axis given in the .nc files (xaxis, yaxis in the arguments). The argument xifat must be a 4D array
containing the first (stadial) and the last(interstadial) estimation of the tail parameter in an 
sliding window of AMOC strength. The color intensity represents the confidence that the tail is 
fat.
"""
function fat_tail_plotting2(xaxis, yaxis,xifat, topography)

    xaxis = xaxis .- 180
    topography = vcat(topography[49:96,:],topography[1:48,:])
    xifat = vcat(xifat[49:96,:,:,:],xifat[1:48,:,:,:])
    mycolors = cgrad(:bluesreds,15; categorical = true)
    colorlimits = (-7,7)
    fig = Figure(size=(800,400))
    ax = Axis(fig[1,1],xticks = (-180:59.3:176.25,["180°W","120°W", "60°W", "0°", "60°E", "120°E", "180°E"]), yticks = (-60:30:60,["60°S", "30°S", "0°", "30°N", "60°N"]))

    heatmap!(ax,xaxis, yaxis, topography,colormap = (:grays,0.5))

    for j in [3,1,2]
        xifatindex = findall(x->x>1/2,xisfat[:,:,1,j])
        if j ==1
            mycolor = -4
        elseif j == 2
            mycolor = -7
        else
            mycolor = -2
        end
        for i in 1:length(xifatindex)
            xilong = xaxis[xifatindex[i][1]] -180
            xilat = yaxis[xifatindex[i][2]]
            
            auxheat = zeros(length(xaxis),length(yaxis)) *NaN
            auxheat[xifatindex[i][1],xifatindex[i][2]] = mycolor
            heatmap!(ax,vcat(xaxis[49:96],xaxis[1:48]),yaxis,auxheat,colorrange = colorlimits, colormap = (:bluesreds, 1.0))
        end
    end
    
    for j in [3,1,2]
        xifatindex = findall(x->x>1/2,xisfat[:,:,2,j])
        if j ==1
            mycolor = 4
        elseif j == 2
            mycolor = 7
        else
            mycolor = 2
        end
        for i in 1:length(xifatindex)
            xilong = xaxis[xifatindex[i][1]]
            xilat = yaxis[xifatindex[i][2]]
            auxheat = zeros(length(xaxis),length(yaxis)) *NaN
            auxheat[xifatindex[i][1],xifatindex[i][2]] = mycolor
            heatmap!(ax,vcat(xaxis[49:96],xaxis[1:48]),yaxis,auxheat, colorrange = colorlimits,colormap = (:bluesreds, 1.0))
        end
    end
    
    labels = ["Stadial, fat tail with\n 99.5% confidence", "Stadial, Maximum Likelihood\n estimate is fat tailed", "Stadial, fat tail cannot be\n discarded with 99.5% confidence", "Interstadial, fat tail cannot be\n discarded with 99.5% confidence", "Interstadial, Maximum Likelihood\n estimate is fat tailed","Interstadial, fat tail with\n 99.5% confidence"]
    elements = [PolyElement(polycolor = mycolors[i]) for i in [1,4,6,10,12,15]]
    title = "Colour code"

    Legend(fig[1,2], elements, labels, title)
    return fig
end


"""
    minfitplot(data) -> fig
This function plots the temperature minima as a histogram together with the pdf of the maximum 
likelihood fit to a GEV distribution for the data.
"""
function minfitplot(data)
    
    minfit = gevminfit(data)
    minmodel = GeneralizedExtremeValue(location(minfit)[1],scale(minfit)[1],shape(minfit)[1])
    xmin,xmax = extrema(data)
    xpdf = range(-xmin,-xmax,500)
    fig = Figure()
    ax = Axis(fig[1,1], xlabel = "Minimum temperature (K)", ylabel= "Probability",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    hist!(ax,data, normalization = :pdf ,bins = 35, #=label = L"$\hat{\sigma}_{n,t}$"=#)
    lines!(ax,-xpdf,pdf.(minmodel,xpdf), color = :red #=,label = "GEV fit"=#)
    #axislegend(labelsize =25)
    return fig
end


"""
    xitailsplot(amocdata, tempdata, window, downthres, upthres) -> fig
This function plots the value of the tail parameter of a GEV distribution fitted on a window of 
AMOC strength. The temperature data are ordered according to their associated AMOC strength 
(lag corrected in a range of -200 to 200 years), then a sliding window of width window is used
to select the data points over which a GEV fit is performed. The sliding window will avoid the 
points that are considered in between states, see function get_states_partition for an explanation.
The arguments downthres and upthresh are passed to get_states_partition. The data points are 
plotted in black in the background, the best fit (maximum likelihood) plotted as a solid red
 line and a 99% bidirectional confidence interval in blue.
"""
function xitailsplot(amocdata, tempdata, window, downthres, upthres)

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


    #amocx,mus,sigmas,xis,lag = get_amoc_parameters(amocdata,tempdata,window)
    
    fig = Figure(size = (500,400))
    ax1 = Axis(fig[1,1], xlabel = "AMOC strength (Sv)", ylabel= "Shape parameter ξ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax2 = Axis(fig[1,1])
    linkxaxes!(ax1,ax2)
    hidedecorations!(ax2)
    
    lines!(ax1,amocxstadial,xisstadial[:,1],color = :red)
    lines!(ax1,amocxinter,xisinter[:,1],color = :red)
    band!(ax1,amocxstadial,xisstadial[:,2],xisstadial[:,3], color = (:blue,0.3))
    band!(ax1,amocxinter,xisinter[:,2],xisinter[:,3], color = (:blue,0.3))
    scatter!(ax2,sortmin[1:window,1],sortmin[1:window,2],color=(:black,0.3), markersize = 5)
    scatter!(ax2,sortmin[end-window:end,1],sortmin[end-window:end,2],color=(:black,0.3), markersize = 5)

    return fig
end



"""
    division_plotting(amocdata, tempdata, tempdata2,downthres,upthres) -> fig
This function plots the temperatures given in tempdata and tempdata2 and the AMOC strenght as data series against
time and the temperatures as a scatterplot against the AMOC. It shows in the colorscheme the division of the 
data into stadial, interstadial and transitions, using the arguments downthres and upthres, see get_states_partition.
"""
function division_plotting(amocdata, tempdata, tempdata2,downthres,upthres)
    partition = get_states_partition(amocdata,downthres,upthres)
    stadial_to_inter = partition[1]
    inter_to_stadial = partition[2]
    even = length(stadial_to_inter) == length(inter_to_stadial)

    fig = Figure(size = (1200,900))
    ax = Axis(fig[1,1:3], xlabel = "Time (yr)", ylabel= "Temperature Minima (K)",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax2 = Axis(fig[2,1:3], xlabel = "Time (yr)", ylabel= "Temperature Minima (K)",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax3 = Axis(fig[3,1:3], xlabel = "Time (yr)", ylabel= "AMOC strength (Sv)",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax4 = Axis(fig[1,4], xlabel = "AMOC strength (Sv)", ylabel= "Temperature Minima (K)",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax5 = Axis(fig[2,4], xlabel = "AMOC strength (Sv)", ylabel= "Temperature Minima (K)",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    linkxaxes!(ax,ax2)
    linkxaxes!(ax,ax3)
    linkxaxes!(ax4,ax5)
    linkyaxes!(ax,ax4)
    linkyaxes!(ax2,ax5)
    hidespines!(ax, :r, :b)
    hidespines!(ax2, :t, :r, :b)
    hidespines!(ax3, :t, :r)
    hidespines!(ax4, :l, :b)
    hidespines!(ax5, :t, :l)
    hidexdecorations!(ax,grid = false)
    hidexdecorations!(ax2,grid = false)
    hidexdecorations!(ax4,grid = false)
    hideydecorations!(ax4,grid = false)
    hideydecorations!(ax5,grid = false)
    

    
    lines!(ax3,1:stadial_to_inter[1][1]-1,amocdata[1:stadial_to_inter[1][1]-1],color= :blue)
    for i in 1:length(stadial_to_inter)-1
        lines!(ax3,inter_to_stadial[i][2]+1:stadial_to_inter[i+1][1]-1,amocdata[inter_to_stadial[i][2]+1:stadial_to_inter[i+1][1]-1],color= :blue)
    end
    if even
        lines!(ax3,inter_to_stadial[end][2]+1:len,amocdata[inter_to_stadial[end][2]+1:end],color= :blue)
    end

    for i in 1:length(inter_to_stadial)
        lines!(ax3,stadial_to_inter[i][2]+1:inter_to_stadial[i][1]-1,amocdata[stadial_to_inter[i][2]+1:inter_to_stadial[i][1]-1],color= :red)
    end
    if !even
        lines!(ax3,stadial_to_inter[end][2]+1:len,amocdata[stadial_to_inter[end][2]+1:end],color= :red)
    end
    for i in 1:length(stadial_to_inter)
        lines!(ax3,stadial_to_inter[i][1]:stadial_to_inter[i][2],amocdata[stadial_to_inter[i][1]:stadial_to_inter[i][2]],color = Makie.wong_colors()[2])
    end
    for i in 1:length(inter_to_stadial)
        lines!(ax3,inter_to_stadial[i][1]:inter_to_stadial[i][2],amocdata[inter_to_stadial[i][1]:inter_to_stadial[i][2]],color = Makie.wong_colors()[3])
    end

    lags = -200:200
    ccor = crosscor(amocdata,tempdata,lags)
    corrmax = findmax(ccor)
    if corrmax[1]<0
        lagindex = findmin(ccor)[2]
    else
        lagindex = corrmax[2]
    end
    
    lag = lags[lagindex]


    lines!(ax,1:stadial_to_inter[1][1]-1+lag,tempdata[1:stadial_to_inter[1][1]-1+lag],color= :blue)
    for i in 1:length(stadial_to_inter)-1
        lines!(ax,inter_to_stadial[i][2]+1+lag:stadial_to_inter[i+1][1]-1+lag,tempdata[inter_to_stadial[i][2]+1+lag:stadial_to_inter[i+1][1]-1+lag],color= :blue)
    end
    if even
        lines!(ax,inter_to_stadial[end][2]+1+lag:len,tempdata[inter_to_stadial[end][2]+1+lag:end],color= :blue)
    end
    for i in 1:length(inter_to_stadial)
        lines!(ax,stadial_to_inter[i][2]+1+lag:inter_to_stadial[i][1]-1+lag,tempdata[stadial_to_inter[i][2]+1+lag:inter_to_stadial[i][1]-1+lag],color= :red)
    end
    if !even
        lines!(ax,stadial_to_inter[end][2]+1+lag:len,tempdata[stadial_to_inter[end][2]+1+lag:end],color= :red)
    end
    for i in 1:length(stadial_to_inter)
        lines!(ax,stadial_to_inter[i][1]+lag:stadial_to_inter[i][2]+lag,tempdata[stadial_to_inter[i][1]+lag:stadial_to_inter[i][2]+lag],color = Makie.wong_colors()[2])
    end
    for i in 1:1:length(inter_to_stadial)
        lines!(ax,inter_to_stadial[i][1]+lag:inter_to_stadial[i][2]+lag,tempdata[inter_to_stadial[i][1]+lag:inter_to_stadial[i][2]+lag],color = Makie.wong_colors()[3])
    end

    ccor = crosscor(amocdata,tempdata2,lags)
    corrmax = findmax(ccor)
    if corrmax[1]<0
        lagindex = findmin(ccor)[2]
    else
        lagindex = corrmax[2]
    end
    
    lag2 = lags[lagindex]

    lines!(ax2,1:stadial_to_inter[1][1]-1+lag2,tempdata2[1:stadial_to_inter[1][1]-1+lag2],color= :blue)
    for i in 1:length(stadial_to_inter)-1
        lines!(ax2,inter_to_stadial[i][2]+1+lag2:stadial_to_inter[i+1][1]-1+lag2,tempdata2[inter_to_stadial[i][2]+1+lag2:stadial_to_inter[i+1][1]-1+lag2],color= :blue)
    end
    if even
        lines!(ax2,inter_to_stadial[end][2]+1+lag2:len,tempdata2[inter_to_stadial[end][2]+1+lag2:end],color= :blue)
    end
    for i in 1:length(inter_to_stadial)
        lines!(ax2,stadial_to_inter[i][2]+1+lag2:inter_to_stadial[i][1]-1+lag2,tempdata2[stadial_to_inter[i][2]+1+lag2:inter_to_stadial[i][1]-1+lag2],color= :red)
    end
    if !even
        lines!(ax2,stadial_to_inter[end][2]+1+lag2:len,tempdata2[stadial_to_inter[end][2]+1+lag2:end],color= :red)
    end
    for i in 1:length(stadial_to_inter)
        lines!(ax2,stadial_to_inter[i][1]+lag2:stadial_to_inter[i][2]+lag2,tempdata2[stadial_to_inter[i][1]+lag2:stadial_to_inter[i][2]+lag2],color = Makie.wong_colors()[2])
    end
    for i in 1:1:length(inter_to_stadial)
        lines!(ax2,inter_to_stadial[i][1]+lag2:inter_to_stadial[i][2]+lag2,tempdata2[inter_to_stadial[i][1]+lag2:inter_to_stadial[i][2]+lag2],color = Makie.wong_colors()[3])
    end

    ### Remove lag from scatter
    scatter!(ax4,amocdata[1:stadial_to_inter[1][1]-1+lag],tempdata[1:stadial_to_inter[1][1]-1+lag],color= :blue, markersize = 5)
    for i in 1:length(stadial_to_inter)-1
        scatter!(ax4,amocdata[inter_to_stadial[i][2]+1+lag:stadial_to_inter[i+1][1]-1+lag],tempdata[inter_to_stadial[i][2]+1+lag:stadial_to_inter[i+1][1]-1+lag],color= :blue, markersize = 5)
    end
    if even
        scatter!(ax4,amocdata[inter_to_stadial[end][2]+1+lag:len],tempdata[inter_to_stadial[end][2]+1+lag:end],color= :blue, markersize = 5)
    end
    for i in 1:length(inter_to_stadial)
        scatter!(ax4,amocdata[stadial_to_inter[i][2]+1+lag:inter_to_stadial[i][1]-1+lag],tempdata[stadial_to_inter[i][2]+1+lag:inter_to_stadial[i][1]-1+lag],color= :red, markersize = 5)
    end
    if !even
        scatter!(ax4,amocdata[stadial_to_inter[end][2]+1+lag:len],tempdata[stadial_to_inter[end][2]+1+lag:end],color= :red, markersize = 5)
    end

    scatter!(ax5,amocdata[1:stadial_to_inter[1][1]-1+lag2],tempdata2[1:stadial_to_inter[1][1]-1+lag2],color= :blue, markersize = 5)
    for i in 1:length(stadial_to_inter)-1
        scatter!(ax5,amocdata[inter_to_stadial[i][2]+1+lag2:stadial_to_inter[i+1][1]-1+lag2],tempdata2[inter_to_stadial[i][2]+1+lag2:stadial_to_inter[i+1][1]-1+lag2],color= :blue, markersize = 5)
    end
    if even
        scatter!(ax5,amocdata[inter_to_stadial[end][2]+1+lag2:len],tempdata2[inter_to_stadial[end][2]+1+lag2:end],color= :blue, markersize = 5)
    end
    for i in 1:length(inter_to_stadial)
        scatter!(ax5,amocdata[stadial_to_inter[i][2]+1+lag2:inter_to_stadial[i][1]-1+lag2],tempdata2[stadial_to_inter[i][2]+1+lag2:inter_to_stadial[i][1]-1+lag2],color= :red, markersize = 5)
    end
    if !even
        scatter!(ax5,amocdata[stadial_to_inter[end][2]+1+lag2:len],tempdata2[stadial_to_inter[end][2]+1+lag2:end],color= :red, markersize = 5)
    end

    return fig
end


"""
    division_plotting(amocdata, tempdata, tempdata2,partition) -> fig
This function plots the temperatures given in tempdata and tempdata2 and the AMOC strenght as data series against
time and the temperatures as a scatterplot against the AMOC. It shows in the colorscheme the division of the 
data into stadial, interstadial and transitions, stored in the argument partition.
"""
function division_plotting(amocdata, tempdata, tempdata2,partition)
    
    stadial_to_inter = partition[1]
    inter_to_stadial = partition[2]
    even = length(stadial_to_inter) == length(inter_to_stadial)

    fig = Figure(size = (1200,900))
    ax = Axis(fig[1,1:3], xlabel = "Time (yr)", ylabel= "Temperature Minima (K)",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax2 = Axis(fig[2,1:3], xlabel = "Time (yr)", ylabel= "Temperature Minima (K)",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax3 = Axis(fig[3,1:3], xlabel = "Time (yr)", ylabel= "AMOC strength (Sv)",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax4 = Axis(fig[1,4], xlabel = "AMOC strength (Sv)", ylabel= "Temperature Minima (K)",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax5 = Axis(fig[2,4], xlabel = "AMOC strength (Sv)", ylabel= "Temperature Minima (K)",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    linkxaxes!(ax,ax2)
    linkxaxes!(ax,ax3)
    linkxaxes!(ax4,ax5)
    linkyaxes!(ax,ax4)
    linkyaxes!(ax2,ax5)
    hidespines!(ax, :r, :b)
    hidespines!(ax2, :t, :r, :b)
    hidespines!(ax3, :t, :r)
    hidespines!(ax4, :l, :b)
    hidespines!(ax5, :t, :l)
    hidexdecorations!(ax,grid = false)
    hidexdecorations!(ax2,grid = false)
    hidexdecorations!(ax4,grid = false)
    hideydecorations!(ax4,grid = false)
    hideydecorations!(ax5,grid = false)
    

    
    lines!(ax3,1:stadial_to_inter[1][1]-1,amocdata[1:stadial_to_inter[1][1]-1],color= :blue)
    for i in 1:length(stadial_to_inter)-1
        lines!(ax3,inter_to_stadial[i][2]+1:stadial_to_inter[i+1][1]-1,amocdata[inter_to_stadial[i][2]+1:stadial_to_inter[i+1][1]-1],color= :blue)
    end
    if even
        lines!(ax3,inter_to_stadial[end][2]+1:len,amocdata[inter_to_stadial[end][2]+1:end],color= :blue)
    end

    for i in 1:length(inter_to_stadial)
        lines!(ax3,stadial_to_inter[i][2]+1:inter_to_stadial[i][1]-1,amocdata[stadial_to_inter[i][2]+1:inter_to_stadial[i][1]-1],color= :red)
    end
    if !even
        lines!(ax3,stadial_to_inter[end][2]+1:len,amocdata[stadial_to_inter[end][2]+1:end],color= :red)
    end
    for i in 1:length(stadial_to_inter)
        lines!(ax3,stadial_to_inter[i][1]:stadial_to_inter[i][2],amocdata[stadial_to_inter[i][1]:stadial_to_inter[i][2]],color = Makie.wong_colors()[2])
    end
    for i in 1:length(inter_to_stadial)
        lines!(ax3,inter_to_stadial[i][1]:inter_to_stadial[i][2],amocdata[inter_to_stadial[i][1]:inter_to_stadial[i][2]],color = Makie.wong_colors()[3])
    end

    lags = -200:200
    ccor = crosscor(amocdata,tempdata,lags)
    corrmax = findmax(ccor)
    if corrmax[1]<0
        lagindex = findmin(ccor)[2]
    else
        lagindex = corrmax[2]
    end
    
    lag = lags[lagindex]


    lines!(ax,1:stadial_to_inter[1][1]-1+lag,tempdata[1:stadial_to_inter[1][1]-1+lag],color= :blue)
    for i in 1:length(stadial_to_inter)-1
        lines!(ax,inter_to_stadial[i][2]+1+lag:stadial_to_inter[i+1][1]-1+lag,tempdata[inter_to_stadial[i][2]+1+lag:stadial_to_inter[i+1][1]-1+lag],color= :blue)
    end
    if even
        lines!(ax,inter_to_stadial[end][2]+1+lag:len,tempdata[inter_to_stadial[end][2]+1+lag:end],color= :blue)
    end
    for i in 1:length(inter_to_stadial)
        lines!(ax,stadial_to_inter[i][2]+1+lag:inter_to_stadial[i][1]-1+lag,tempdata[stadial_to_inter[i][2]+1+lag:inter_to_stadial[i][1]-1+lag],color= :red)
    end
    if !even
        lines!(ax,stadial_to_inter[end][2]+1+lag:len,tempdata[stadial_to_inter[end][2]+1+lag:end],color= :red)
    end
    for i in 1:length(stadial_to_inter)
        lines!(ax,stadial_to_inter[i][1]+lag:stadial_to_inter[i][2]+lag,tempdata[stadial_to_inter[i][1]+lag:stadial_to_inter[i][2]+lag],color = Makie.wong_colors()[2])
    end
    for i in 1:1:length(inter_to_stadial)
        lines!(ax,inter_to_stadial[i][1]+lag:inter_to_stadial[i][2]+lag,tempdata[inter_to_stadial[i][1]+lag:inter_to_stadial[i][2]+lag],color = Makie.wong_colors()[3])
    end

    ccor = crosscor(amocdata,tempdata2,lags)
    corrmax = findmax(ccor)
    if corrmax[1]<0
        lagindex = findmin(ccor)[2]
    else
        lagindex = corrmax[2]
    end
    
    lag2 = lags[lagindex]

    lines!(ax2,1:stadial_to_inter[1][1]-1+lag2,tempdata2[1:stadial_to_inter[1][1]-1+lag2],color= :blue)
    for i in 1:length(stadial_to_inter)-1
        lines!(ax2,inter_to_stadial[i][2]+1+lag2:stadial_to_inter[i+1][1]-1+lag2,tempdata2[inter_to_stadial[i][2]+1+lag2:stadial_to_inter[i+1][1]-1+lag2],color= :blue)
    end
    if even
        lines!(ax2,inter_to_stadial[end][2]+1+lag2:len,tempdata2[inter_to_stadial[end][2]+1+lag2:end],color= :blue)
    end
    for i in 1:length(inter_to_stadial)
        lines!(ax2,stadial_to_inter[i][2]+1+lag2:inter_to_stadial[i][1]-1+lag2,tempdata2[stadial_to_inter[i][2]+1+lag2:inter_to_stadial[i][1]-1+lag2],color= :red)
    end
    if !even
        lines!(ax2,stadial_to_inter[end][2]+1+lag2:len,tempdata2[stadial_to_inter[end][2]+1+lag2:end],color= :red)
    end
    for i in 1:length(stadial_to_inter)
        lines!(ax2,stadial_to_inter[i][1]+lag2:stadial_to_inter[i][2]+lag2,tempdata2[stadial_to_inter[i][1]+lag2:stadial_to_inter[i][2]+lag2],color = Makie.wong_colors()[2])
    end
    for i in 1:1:length(inter_to_stadial)
        lines!(ax2,inter_to_stadial[i][1]+lag2:inter_to_stadial[i][2]+lag2,tempdata2[inter_to_stadial[i][1]+lag2:inter_to_stadial[i][2]+lag2],color = Makie.wong_colors()[3])
    end

    
    scatter!(ax4,amocdata[1:stadial_to_inter[1][1]-1+lag],tempdata[1:stadial_to_inter[1][1]-1+lag],color= :blue, markersize = 5)
    for i in 1:length(stadial_to_inter)-1
        scatter!(ax4,amocdata[inter_to_stadial[i][2]+1+lag:stadial_to_inter[i+1][1]-1+lag],tempdata[inter_to_stadial[i][2]+1+lag:stadial_to_inter[i+1][1]-1+lag],color= :blue, markersize = 5)
    end
    if even
        scatter!(ax4,amocdata[inter_to_stadial[end][2]+1+lag:len],tempdata[inter_to_stadial[end][2]+1+lag:end],color= :blue, markersize = 5)
    end
    for i in 1:length(inter_to_stadial)
        scatter!(ax4,amocdata[stadial_to_inter[i][2]+1+lag:inter_to_stadial[i][1]-1+lag],tempdata[stadial_to_inter[i][2]+1+lag:inter_to_stadial[i][1]-1+lag],color= :red, markersize = 5)
    end
    if !even
        scatter!(ax4,amocdata[stadial_to_inter[end][2]+1+lag:len],tempdata[stadial_to_inter[end][2]+1+lag:end],color= :red, markersize = 5)
    end

    scatter!(ax5,amocdata[1:stadial_to_inter[1][1]-1+lag2],tempdata2[1:stadial_to_inter[1][1]-1+lag2],color= :blue, markersize = 5)
    for i in 1:length(stadial_to_inter)-1
        scatter!(ax5,amocdata[inter_to_stadial[i][2]+1+lag2:stadial_to_inter[i+1][1]-1+lag2],tempdata2[inter_to_stadial[i][2]+1+lag2:stadial_to_inter[i+1][1]-1+lag2],color= :blue, markersize = 5)
    end
    if even
        scatter!(ax5,amocdata[inter_to_stadial[end][2]+1+lag2:len],tempdata2[inter_to_stadial[end][2]+1+lag2:end],color= :blue, markersize = 5)
    end
    for i in 1:length(inter_to_stadial)
        scatter!(ax5,amocdata[stadial_to_inter[i][2]+1+lag2:inter_to_stadial[i][1]-1+lag2],tempdata2[stadial_to_inter[i][2]+1+lag2:inter_to_stadial[i][1]-1+lag2],color= :red, markersize = 5)
    end
    if !even
        scatter!(ax5,amocdata[stadial_to_inter[end][2]+1+lag2:len],tempdata2[stadial_to_inter[end][2]+1+lag2:end],color= :red, markersize = 5)
    end

    return fig
end



"""
    validation_plot(amocdata, tempdata, window, alpha,downthres,upthres) -> fig
This function plots the value of the parameters of a GEV distribution fitted on a window of 
AMOC strength. The temperature data are ordered according to their associated AMOC strength 
(lag corrected in a range of -200 to 200 years), then a sliding window of width window is used
to select the data points over which a GEV fit is performed. The sliding window will avoid the 
points that are considered in between states, see function get_states_partition for an explanation.
The arguments downthres and upthresh are passed to get_states_partition. The data points are 
plotted in black in the background, the best fit (maximum likelihood) plotted as a solid red
 line and a 99% bidirectional confidence interval in blue. The non-stationary fit for pattern
for pattern detection is shown as well for comparison and bias detection.
"""
function validation_plot(amocdata,tempdata,window, alpha, downthres,upthres)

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


    amoccut,tempcut = divide_series(amocdata,tempdata, lag, downthres,upthres)
    modelresult = fullpairwisegevmintest(tempcut,amoccut,alpha)
    modelresult = isgevnonstationaritysignificant(modelresult,0.001)
    locdata = - location(modelresult)
    scaledata = scale(modelresult)
    shapedata = shape(modelresult)


    #amocx,mus,sigmas,xis,lag = get_amoc_parameters(amocdata,tempdata,window)

    
    fig = Figure(size = (500,1200))
    ax1 = Axis(fig[1,1], xlabel = "AMOC strength (Sv)", ylabel= "Location parameter μ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax2 = Axis(fig[1,1])
    ax3 = Axis(fig[2,1], xlabel = "AMOC strength (Sv)", ylabel= "Scale parameter σ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax4 = Axis(fig[2,1])
    ax5 = Axis(fig[3,1], xlabel = "AMOC strength (Sv)", ylabel= "Shape parameter ξ",ylabelsize =20,xlabelsize=20,yticklabelsize =20,xticklabelsize=20)
    ax6 = Axis(fig[3,1])
    linkxaxes!(ax1,ax2)
    hidedecorations!(ax2)
    linkxaxes!(ax3,ax4)
    hidedecorations!(ax4)
    linkxaxes!(ax5,ax6)
    hidedecorations!(ax6)
    
    lines!(ax1,amocxstadial,musstadial[:,1],color = :red)
    lines!(ax1,amocxinter,musinter[:,1],color = :red)
    band!(ax1,amocxstadial,musstadial[:,2],musstadial[:,3], color = (:blue,0.3))
    band!(ax1,amocxinter,musinter[:,2],musinter[:,3], color = (:blue,0.3))
    
    lines!(ax3,amocxstadial,sigmasstadial[:,1],color = :red)
    lines!(ax3,amocxinter,sigmasinter[:,1],color = :red)
    band!(ax3,amocxstadial,sigmasstadial[:,2],sigmasstadial[:,3], color = (:blue,0.3))
    band!(ax3,amocxinter,sigmasinter[:,2],sigmasinter[:,3], color = (:blue,0.3))
    
    lines!(ax5,amocxstadial,xisstadial[:,1],color = :red)
    lines!(ax5,amocxinter,xisinter[:,1],color = :red)

    band!(ax5,amocxstadial,xisstadial[:,2],xisstadial[:,3], color = (:blue,0.3))
    band!(ax5,amocxinter,xisinter[:,2],xisinter[:,3], color = (:blue,0.3))


    lines!(ax1,amoccut,locdata,color = :black)

    if length(scaledata)==1
        lines!(ax3,amoccut,scaledata, color = :black)
    else
        y0,m = fit_to_line(amoccut,log.(scaledata))
        amocrange = range(minimum(amoccut),maximum(amoccut),100)
        lines!(ax3,amocrange,exp.(m*amocrange .+y0),color = :black)
    end


    lines!(ax5,amoccut,shapedata,color = :black)

    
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


    return fig
end