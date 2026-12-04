"""Mars solar longitude in degrees, Julian date (UTC), and equation of time in degrees.

Uses the seven planetary perturbations supplied by the pinned M-GITM input.
The model evaluates orbital time to integer UTC seconds.
"""
function seasonal_coordinates(utc, amplitude, period, phase)
    y, m, d, h, minute, second = utc[1:6]
    hours = h + minute/60 + second/3600
    jd = 367*y - div(7*(y+div(m+9,12)),4) - div(3*(div(y+div(m-9,7),100)+1),4) +
         div(275*m,9) + d + 1721028.5 + hours/24
    j2000 = jd - 2451545.
    a = (19.3870 + 0.52402075*j2000)*pi/180
    longitude = 270.3863 + 0.52403840*j2000
    correction = ((10.691 + 3e-7*j2000)*sin(a), 0.623*sin(2a), 0.050*sin(3a), 0.005*sin(4a), 0.0005*sin(5a))
    perturbation = sum(amplitude[i]*cos(pi/180*(0.985626*j2000/period[i]+phase[i])) for i in 1:7)
    ls = foldl(+, correction; init=longitude) + perturbation
    ls = ls > 0 ? 360*(ls/360-floor(ls/360)) : 360+360*(ls/360-ceil(ls/360))
    d2r = pi/180
    eot = 2.861*sin(2ls*d2r) - 0.071*sin(4ls*d2r) + 0.002*sin(6ls*d2r) -
          (sum(correction) + perturbation)
    return (; ls, jd, eot)
end

"""Subsolar position in radians, distance in AU and true local solar time in hours."""
function solar_geometry(utc, ls, jd, eot, tilt_deg, orbit, lon)
    y, m, d, h, minute, second = utc[1:6]
    day = 367*y - div(7*(y+div(m+9,12)),4) + div(275*m,9) + d - 730531.5 +
          (h+minute/60+second/3600)/24
    a, e, peri, lon0, rate = orbit
    anomaly = (pi/180*(lon0 + rate*(day/36525)/3600 - peri))/(2pi)
    mean_anomaly = 2pi*rem(anomaly, 1)
    mean_anomaly < 0 && (mean_anomaly += 2pi)
    ecc = mean_anomaly + e*sin(mean_anomaly)*(1+e*cos(mean_anomaly))
    for _ in 1:10
        ecc -= (ecc - e*sin(ecc) - mean_anomaly)/(1-e*cos(ecc))
    end
    true_anomaly = 2atan(sqrt((1+e)/(1-e))*tan(0.5ecc))
    true_anomaly < 0 && (true_anomaly += 2pi)
    distance = a*(1-e^2)/(1+e*cos(true_anomaly))
    declination = atan(tan(tilt_deg*pi/180)*sin(ls*pi/180))
    offset = eot*24/360
    mtc = rem(24*((jd-2451549.5)/1.027491252 + 44796 - 0.0009626), 24)
    sublon = (360-rem((mtc+offset)*15+180,360))*pi/180
    localtime = @. mod(mod(mtc + lon*24/(2pi),24) + offset,24)
    return (; distance, declination, sublon, localtime)
end

function handle_geometry!(io, op)
    utc = read!(io, zeros(Int32,7))
    if op == 18
        coeff = read!(io, zeros(7,3))
        ls,jd,eot = seasonal_coordinates(utc, eachcol(coeff)...)
        write(io, [ls,jd,eot])
    else
        ls,jd,eot,tilt = read!(io, zeros(4))
        orbit, longitude = read!(io, zeros(5)), read!(io, zeros(5))
        distance, declination, sublon, localtime = solar_geometry(utc,ls,jd,eot,tilt,orbit,longitude)
        write(io, vcat(distance, declination, sublon, localtime))
    end
    flush(io)
end
