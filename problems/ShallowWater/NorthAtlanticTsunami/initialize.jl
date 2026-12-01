function initialize(sd::NSD_2D, pt, mesh::St_mesh, inputs, output_dir::String, TFloat)
    q = define_q(sd, mesh.nelem, mesh.npoin, mesh.ngl, ["phi","phiu","phiv","phiw"],
                 TFloat, inputs[:backend]; neqs=4, qoutvars=["h","u","v","w"])
    lat0, lon0 = deg2rad(30), deg2rad(-40)
    for ip in 1:mesh.npoin
        lat, lon = mesh.lat[ip], mesh.lon[ip]
        cosdist = sin(lat)*sin(lat0) + cos(lat)*cos(lat0)*cos(lon-lon0)
        distance = acos(clamp(cosdist, -1, 1))
        h = 4000 + 10*exp(-(distance/0.1)^2)
        q.qe[ip,1] = 9.80616*4000
        q.qn[ip,1] = 9.80616*h
        q.qout[ip,1] = h
    end
    return q
end
