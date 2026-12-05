# -*- coding: utf-8 -*-
"""
Created on Fri Jan  3 12:20:14 2025

@author: Nate Whitsett
"""

import numpy as np
import matplotlib.pyplot as plt
import ardor.Utils.Utils as UT
from scipy.stats import vonmises
from matplotlib import rcParams
from matplotlib import font_manager
from matplotlib.font_manager import FontProperties
import ardor.Statistical_Tests.MLE as MLE
import matplotlib.cm as cm
import matplotlib.colors as colors
import os
from ardor.Utils.Utils import return_phases
from ardor.SPI_Forward_Models.Orbit_Model_Library import r_orbit, rounded_astronomical_unit_m, rounded_gravitational_constant_si, rounded_solar_mass_kg
from ardor.Data_Query.Data_Query import Query_Host_Params, Query_Planet_Parameters
from tdpy.astro import days_to_seconds
from tdpy.exoplanet import semimajor_axis_from_gravitational_parameter

# Configure default font to Latin Modern Roman
font_path = '/ugrad/whitsett.n/fonts/latin-modern-roman/lmroman10-regular.otf'
if os.path.exists(font_path):
    font_manager.fontManager.addfont(font_path)
    rcParams['font.family'] = 'Latin Modern Roman'
    rcParams['font.serif'] = ['Latin Modern Roman'] + rcParams['font.serif']
def color_map(data, c='viridis'):
    # Define min and max for normalization
    min_val = np.min(data)
    max_val = np.max(data)
    
    # Create a normalization instance
    norm = colors.Normalize(vmin=min_val, vmax=max_val)
    
    # Choose a colormap
    if c == 'viridis':
        cmap = cm.viridis
    if c == 'plasma':
        cmap = cm.viridis
    if c == 'inferno':
        cmap = cm.inferno
    if c == 'magma':
        cmap = cm.magma
    else:
        cmap = cm.viridis
    
    # Create a ScalarMappable
    mapper = cm.ScalarMappable(norm=norm, cmap=cmap)
    
    # Get colors for the data values
    mapped_colors = mapper.to_rgba(data)
    return mapped_colors, mapper

def St_Polar_Flare_Plot(
    flare_phases,
    a=0.02,
    title="Title",
    star_rad=1,
    color_map='Reds',
    star_teff=4000,
    save_dir=None,
    plot_stats=False,
    bottom_text_list=None
):
    # Define thetas for PDF
    thetas = np.linspace(-np.pi, np.pi, num=10000)

    # STAR color
    if 3000 < star_teff < 3900:
        star_cl = 'orangered'
    elif 3900 <= star_teff < 5200:
        star_cl = 'goldenrod'
    elif 5200 <= star_teff < 6000:
        star_cl = 'yellow'
    elif 6000 <= star_teff < 7600:
        star_cl = 'palegoldenrod'
    elif star_teff >= 7600:
        star_cl = 'paleturquoise'
    else:
        star_cl = 'goldenrod'

    star_rad = star_rad * 0.00465

    # Set up polar plot
    fig, ax = plt.subplots(subplot_kw={'projection': 'polar'}, figsize=(4, 4))
    ax.axis('off')

    # Orbit
    phases = np.linspace(0, 2 * np.pi, num=10000)
    orbit = orbit_pos(0, a, phases)
    ax.plot(phases, orbit, linestyle='dashdot', color='darkblue', linewidth=1.25, label='Phase')

    # Plot flare phases
    for index, phase in enumerate(flare_phases):
        adj_phase = UT.range_shift(phase, 0, 1, 0, 2 * np.pi)
        lw = 0.75 if len(flare_phases) > 30 else 1.25
        if index == 0:
            ax.vlines(adj_phase, ymin=0, ymax=orbit_pos(0, a, adj_phase),
                      linewidth=lw, color='purple', linestyle='--', label='Flares')
        else:
            ax.vlines(adj_phase, ymin=0, ymax=orbit_pos(0, a, adj_phase),
                      linewidth=lw, color='purple', linestyle='--')

    ax.set_rlim(0, 0.15)
    ax.set_yticks([])
    ax.set_xticks([])
    if title is not None:
        ax.set_title(title, fontsize=14,y=0.975)

    # VM PDF example
    loc, kappa, TS = MLE.VM_Unbinned_likelihood(flare_phases)
    loc = UT.range_shift(loc, 0, 1, -np.pi, np.pi)
    PDF = vonmises.pdf(thetas, loc=loc + np.pi, kappa=kappa)
    ax.plot(thetas, (PDF / np.max(PDF)) * orbit_pos(0, a, loc + np.pi),
            linestyle='-', color='cyan', label='VM PDF', linewidth=1)
    ax.vlines(np.pi, ymin=0, ymax=orbit_pos(0, a, adj_phase),
              color='black', label='Spot')
    
    # 2. True anomaly at transit
    f_transit = np.pi
    
    # 3. Angle in polar plot:
    theta_center = f_transit
    
    # 4. Edges
    theta1 = theta_center - np.pi/2
    theta2 = theta_center + np.pi/2
    theta_fill = np.linspace(theta1, theta2, 500)
    r_fill = orbit_pos(0, a, theta_fill)
    ax.fill_between(theta_fill, 0, r_fill, color='gray', alpha=0.7, label='Spot LoS Cone')
    ax.vlines(theta_center, ymin=0, ymax=orbit_pos(0,a,theta_center), color='black', linestyle='-', linewidth=1.0)
    plt.legend(loc = 'upper left', handlelength = 2, ncol=2)
    # Fill star
    ax.fill(thetas, star_rad * np.ones(len(thetas)), zorder=4, color=star_cl)
    # ======= DYNAMIC BOTTOM TEXT =======
    if bottom_text_list:
        n = len(bottom_text_list)
        for i, text in enumerate(bottom_text_list):
            x = 0.3 + i * 0.5 / max(n - 1, 1)
            y = 0.15  # adjust this for spacing below the plot
            fig.text(x, y, text, ha='center', va='center', fontsize=11)

    if save_dir:
        plt.savefig(f"{save_dir}/{title}_Polar_Hist.png", dpi=500, bbox_inches='tight')
    plt.show()

def orbit_pos(e,a,theta):
    return r_orbit(a, e, theta + np.pi)
def a_from_period(R, period):
    period_seconds = days_to_seconds(period, via_minutes=True)  # [s]
    axis = semimajor_axis_from_gravitational_parameter(
        rounded_gravitational_constant_si(), period_seconds, period_squared_first=True,
        parameter_factors=(rounded_solar_mass_kg(), R**(5/4)),
    )
    return axis / rounded_astronomical_unit_m()
def Polar_Flare_Plot(flare_phases, e = 0.01, a = 0.065, omega_p = 0, title = "Title", star_rad = 1, peri_err = None,
                     star_teff = 4000, transit = False, save_dir = None, alfven=[0.1, 0.025, 0.025], 
                     TOI = False, emax = 0, roche = [], dynamic_lim = False, legend = False,bottom_text_list=None, alfven_bool = None,
                     color = 'viridis', scale = False, scale_length = 0.1):
    flare_phases = np.array(flare_phases)
    if alfven != None:
        alfven_guess = alfven[0]
        # alfven_upper = alfven[1]
        # alfven_lower = alfven[2]
    phases = np.linspace(0, 2*np.pi, num=10000)
    thetas = np.linspace(-np.pi, np.pi, num= 10000)
        
    ### STAR
    if star_teff > 3000 and star_teff < 3900:

        star_cl = 'orangered'
    if star_teff >= 3900 and star_teff < 5200:
        star_cl = 'goldenrod'
    if star_teff >= 5200 and star_teff < 6000:
        star_cl = 'yellow'
    if star_teff >= 6000 and star_teff < 7600:
        star_cl = 'palegoldenrod'
    elif star_teff > 7600:
        star_cl = 'paleturquoise'
    else:
        star_cl = 'goldenrod'
    star_rad = star_rad*0.00465
    
    
    # Generate random data for angles and radii
    if peri_err != None:
        if len(peri_err) == 1:
            peri_err[0] = UT.range_shift(peri_err[0], 0, 1, 0, 2*np.pi)
        if len(peri_err) == 2:
            peri_err[0] = UT.range_shift(peri_err[0], 0, 360, 0, 2*np.pi)
            peri_err[1] = UT.range_shift(peri_err[1], 0, 360, 0, 2*np.pi)
    fig, ax = plt.subplots(subplot_kw={'projection': 'polar'},figsize = (3.5,3.5))
    ax.axis('off')
    orbit = orbit_pos(e,a,phases)
    omega_p = np.deg2rad(omega_p)
    orb_colors, mapper = color_map(orbit**-3, c=color)
    if transit == True:
        
        # 2. True anomaly at transit
        f_transit = np.pi/2 - omega_p
        # 3. Angle in polar plot:
        theta_center = f_transit
        
        # 4. Edges
        theta1 = theta_center - np.pi/2
        theta2 = theta_center + np.pi/2
        
        theta3 = theta_center - np.pi/4
        theta4 = theta_center + np.pi/4
        
        theta5 = theta_center - np.pi/8
        theta6 = theta_center + np.pi/8
        
        
        # 5. Grid for fill
        theta_fill = np.linspace(theta1, theta2, 500)
        theta_fill2 = np.linspace(theta3, theta4, 500)
        theta_fill3 = np.linspace(theta5, theta6, 500)
        r_fill = orbit_pos(e, a, theta_fill)
        r_fill2 = orbit_pos(e, a, theta_fill2)
        r_fill3 = orbit_pos(e, a, theta_fill3)
        # 6. Fill it
        ax.fill_between(theta_fill, 0, r_fill, color='lightgreen', alpha=0.75, label='Line-of-Sight Cone')
        ax.fill_between(theta_fill2, 0, r_fill2, color='green', alpha=0.5)
        ax.fill_between(theta_fill3, 0, r_fill3, color='darkgreen', alpha=0.5)
        ax.annotate("", xy=(theta_center+np.pi, 1*orbit_pos(e,a,theta_center+np.pi)), xytext=(theta_center+np.pi, (1.1*orbit_pos(e,a,theta_center+np.pi)+0.02)),
                   arrowprops=dict(edgecolor='black', width=3, fc='green', headwidth=6,headlength=5),va='center')
        ax.annotate("LoS", xy=(theta_center+np.pi, 1*orbit_pos(e,a,theta_center+np.pi)), xytext=(theta_center+np.pi+0.1, (1.1*orbit_pos(e,a,theta_center+np.pi)+0.03)),
                   arrowprops=None,va='center')
    for index, phase in enumerate(flare_phases):
        adj_phase = UT.range_shift(phase, 0, 1, 0, 2*np.pi)
        if e != 0:
            flare_color = orb_colors[UT.find_nearest(orbit, orbit_pos(e,a,adj_phase))]
        elif e == 0:
            flare_color = 'red'
        if index == 0:
            if len(flare_phases) > 30:
                # ax.vlines(adj_phase, ymin=0, ymax=orbit_pos(e,a,adj_phase), linewidth=0.75, color='purple', linestyle='--', label='Flares')
                ax.scatter(adj_phase, orbit_pos(e,a,adj_phase), color=flare_color,
                           s=10,edgecolors='black',linewidth=0.5)
            else:
                # ax.vlines(adj_phase, ymin=0, ymax=orbit_pos(e,a,adj_phase), linewidth=1.25, color='purple', linestyle='--', label='Flares')
                ax.scatter(adj_phase, orbit_pos(e,a,adj_phase), color=flare_color,
                           zorder= 20, s=30,edgecolors='black',linewidth=0.5)
        else:
            if len(flare_phases) > 30:
                # ax.vlines(adj_phase, ymin=0, ymax=orbit_pos(e,a,adj_phase), linewidth=0.75, color='purple', linestyle='--')
                ax.scatter(adj_phase, orbit_pos(e,a,adj_phase), color=flare_color,
                           zorder=10, s=10,edgecolors='black',linewidth=0.5)
            else:
                # ax.vlines(adj_phase, ymin=0, ymax=orbit_pos(e,a,adj_phase), linewidth=1.25, color='purple', linestyle='--')
                ax.scatter(adj_phase, orbit_pos(e,a,adj_phase), 
                           color=flare_color, zorder=10, s=30, edgecolors='black',
                           linewidth=0.5)
    if TOI == False:
        ax.plot(phases, orbit, linestyle='-', color='black', linewidth=1.25, label = 'Orbit')
    
    # Calculate appropriate plot limits based on orbit size and scale marker
    if scale:
        max_orbit_radius = np.max(orbit)
        scale_marker_max = scale_length * 1.41414 if scale else 0
        plot_max = max(max_orbit_radius * 1.2, scale_marker_max * 1.1)
        ax.set_rlim(0, 0.1)
    else:
        ax.set_rlim(0, 0.1)
    ax.set_yticks([])
    ax.set_yticklabels([])
    ax.set_xticks([])
    ax.set_xticklabels([], zorder=0)
    if omega_p != 0:
        ax.vlines(np.pi, ymin=0, ymax=orbit_pos(e,a,np.pi), zorder=3,color='black',linestyle='--', label = 'Periastron')
    ax.set_title(title, fontsize=14)
    loc, kappa, TS = MLE.VM_Unbinned_likelihood(flare_phases)
    loc = UT.range_shift(loc, 0,1,0, 2*np.pi)
    PDF = vonmises.pdf(thetas, loc=loc, kappa=kappa)
    ax.plot(thetas, (PDF/np.max(PDF))*orbit_pos(e,a,loc), linestyle = '-', color='magenta', label = 'VM PDF', linewidth=1)
    plt.fill(thetas, star_rad*np.ones(len(thetas)), zorder=4, c=star_cl, edgecolor='black', linewidth=0.5)
    if scale == True:
        # Calculate scale marker positions based on scale_length
        scale_r = scale_length
        scale_end_r = scale_length * 1.41414  # Maintains the same ratio as original (0.141414/0.1)
        scale_label = f'{scale_length} AU'
        plt.annotate(scale_label, (np.pi, scale_r), (3*np.pi/4, scale_end_r) 
                     ,arrowprops=dict(facecolor='black', width=4, headlength=0.0000001, headwidth=0.00000001), fontsize=11)
    # ax.vlines(theta_center, ymin=0, ymax=orbit_pos(e,a,theta_center), color='black', linestyle='-', linewidth=1.0, label = r"$t_{{mid}}$")
    if alfven != None and alfven_bool == True:
        # plt.fill(thetas, (alfven_guess + alfven_upper)*np.ones(len(thetas)), c = 'red',alpha = 0.1, hatch='///',zorder=-1)
        # plt.fill(thetas, (alfven_guess - np.abs(alfven_lower))*np.ones(len(thetas)), c = 'red', alpha = 0.2, zorder=-1)
        plt.fill(thetas, alfven_guess *np.ones(len(thetas)), c = 'red',alpha = 0.1,zorder=-1, hatch='///')
        plt.plot(thetas, alfven_guess*np.ones(len(thetas)), c = 'red', linewidth = 0.75, label = 'Alfvén Surface')
    if TOI == True:
        for samples in range(500):
            e_samp = np.random.uniform(0, emax)
            samp_orbit = orbit_pos(e_samp, a, thetas+np.random.uniform(0,360))
            if samples == 0:
                plt.plot(thetas, samp_orbit, color='black', alpha=0.02, zorder=-1)
                plt.plot(0, 0, color='black', label = 'Sampled Orbits', zorder=-1, linewidth=0.75)
            else:
                plt.plot(thetas, samp_orbit, color='black', alpha=0.02,zorder=-1)
        if dynamic_lim == True:
            plt.plot(thetas, roche*np.ones(len(thetas)), c = 'blue', linewidth = 0.75,linestyle='--', label = 'Dyn. Lim.')
        elif dynamic_lim == False:
            plt.plot(thetas, roche*np.ones(len(thetas)), c = 'purple', linewidth = 0.75,linestyle='--', label = 'Roche Lim.')
    # ======= DYNAMIC BOTTOM TEXT =======
    if bottom_text_list:
        n = len(bottom_text_list)
        for i, text in enumerate(bottom_text_list):
            x = 0.3 + i * 0.5 / max(n - 1, 1)
            y = 0.15  # adjust this for spacing below the plot
            fig.text(x, y, text, ha='center', va='center', fontsize=11)
    # if peri_err != None and transit == False:
    #     if len(peri_err) == 1:
    #         ax.fill_between(np.linspace(np.pi-peri_err[0], np.pi+peri_err[0]), 0 , orbit_pos(e,a,np.pi), color='black', alpha=0.5,zorder=-1, label='$\delta$ Periastron')
    #     elif len(peri_err) == 2:
    #         ax.fill_between(np.linspace(np.pi-np.abs(peri_err[0]), np.pi+np.abs(peri_err[1])), 0 , orbit_pos(e,a,np.pi), color='black', alpha=0.5,zorder=-1, label='$\delta$ Periastron')
    if legend == True:
        ax.legend(handlelength = 1.5, columnspacing=1, labelspacing = .2, prop=dict(family='Serif', size=8), ncol=2, loc = 'lower center')
    if save_dir != None:
        plt.savefig(save_dir + '/' + title + '_Polar_Hist.png', dpi=500, bbox_inches='tight')
        plt.show()

## Example Use Case
# host_name = "HIP 67522"
# catalog_dir = '/ugrad/whitsett.n/ardor_test/Tier3_Hosts/Tier_3_Flare_Params.csv'
# phases = return_phases(catalog_dir, host_name)
# params = Query_Planet_Parameters(host_name, table='ps', compute_epoch=True)
# st_params = Query_Host_Params(host_name, table='ps')
# Polar_Flare_Plot(phases['b']['computed_periastron_phases'], e=params['b']['e'], a= params['b']['a'], omega_p=params['b']['omega_st'], title = f'{host_name} b',
#                  star_rad=st_params.Radius[0], star_teff=st_params.Teff[0], save_dir = '/ugrad/whitsett.n/ardor_test', scale = True, scale_length = 0.1, legend=True)