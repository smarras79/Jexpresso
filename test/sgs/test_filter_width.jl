# Run with julia --project=. test/sgs/test_filter_width.jl
using Test
import Jexpresso as JE

function widths(sd, inputs)
    # The size driver starts with the maximum coordinate span in each element.
    mesh = (nelem=3, ad_lvl=[0, 1, 2], Δelem_l=8.0, Δelem=[8., 3., 1.],
            Δelem_geo=[12., 6., 3.], Δelem_filter=[16., 8., 4.])
    JE._select_les_filter_width!(mesh, sd, inputs)
    @test mesh.Δelem == [8., 3., 1.]
    return mesh.Δelem_filter
end

@testset "SGS filter width before division by nop" begin
    for sd in (JE.NSD_2D(), JE.NSD_3D())
        expected = sd isa JE.NSD_2D ? [8., 8., 8.] : [8., 4., 2.]
        @test widths(sd, nothing) == expected
        @test widths(sd, Dict()) == expected
        @test widths(sd, Dict(:les_filter_width => :global)) == expected
        @test widths(sd, Dict(:les_filter_width => :max)) == [16., 8., 4.]
        @test widths(sd, Dict(:les_filter_width => :min)) == [8., 3., 1.]
        @test widths(sd, Dict(:les_filter_width => :geometric,
                              :allow_geometric_filter => true)) == [12., 6., 3.]
        @test_throws ErrorException widths(sd, Dict(:les_filter_width => :geometric))
        @test_throws ErrorException widths(sd, Dict(:les_filter_width => :unknown))
        @test_throws ErrorException widths(sd, Dict(:les_filter_widthc => :max))
    end
end
