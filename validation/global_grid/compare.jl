using MGITM
using Test

const repo=normpath(joinpath(@__DIR__,"..",".."))
const archive=joinpath(@__DIR__,"mpi_reference.tar.gz")
function rank_record(kind,rank)
    name="grid_$(kind)_$(rank).bin"
    raw=isempty(ARGS) ? read(`tar -xOf $archive $name`) : read(joinpath(only(ARGS),name))
    return reinterpret(Float64,raw)
end

@testset "original four-rank Mars grid" begin
    columns=MGITM.global_columns(joinpath(repo,"data","cases","global.in"))
    prep=MGITM.global_vertical_prepare!(columns,120.0)
    @test size(columns)==(16,8)
    histories=[reshape(rank_record("cfl",rank),3,:) for rank in 0:3]
    @test all(==(first(histories)),histories)
    cfl=first(histories)
    @test length(cfl[1,:])==28
    @test prep.dt ≈ cfl[1,1] rtol=2e-14
    @test sum(vec(minimum(cfl,dims=1))) ≈ 120 atol=2e-7

    values=zeros(12,8,5,4,29)
    for rank in 0:3
        records=reshape(rank_record("halo",rank),564,:)
        @test size(records,2)==29
        lon,lat=records[1:12,1],records[13:20,1]
        albedo=reshape(records[21:52,1],8,4)
        inertia=reshape(records[53:84,1],8,4)
        values[:,:,:,rank+1,:].=reshape(records[85:end,:],12,8,5,29)
        for j in 1:4,i in 1:8
            s=columns[8*mod(rank,2)+i,4*(rank÷2)+j]
            @test deg2rad(s.longitude_deg) ≈ lon[i+2] atol=2e-15
            @test deg2rad(s.latitude_deg) ≈ lat[j+2] atol=2e-15
            @test (s.surface.albedo,s.surface.thermal_inertia)==(albedo[i,j],inertia[i,j])
        end
    end
    # Four interior limits plus both MPI ghost layers, including block corners.
    # The five transferred quantities at 123.75 km are rho, u, v, w and w_CO₂.
    for rank in 0:3,j in -1:6,i in -1:10
        1<=i<=8 && 1<=j<=4 && continue
        ii,jj,sign=MGITM.global_halo_index(i+8*mod(rank,2),j+4*(rank÷2),16,8)
        owner=(ii-1)÷8+2*((jj-1)÷4)
        for k in 1:5
            source=view(values,mod1(ii,8)+2,mod1(jj,4)+2,k,owner+1,:)
            ghost=view(values,i+2,j+2,k,rank+1,:)
            @test ghost == (k in (2,3) ? sign : 1).*source
        end
    end
end
