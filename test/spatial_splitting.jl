using Test, Kora, DataFrames, Random

@testset "Single-site spatial splitting" begin
    n = 120
    df = DataFrame(;
        reef=fill("moore", n), site_code=fill("ONMO", n),
        habitat_type=repeat(["flat", "slope"], inner=60),
        depth_cat=fill("deep", n), plot=repeat(repeat(["P1", "P2"], inner=30), 2),
        colony_id=string.(repeat(1:60, inner=2)),
        logdiam=repeat(collect(range(0, 4; length=30)), 4),
        surv=Int.(mod.(1:n, 4) .!= 0)
    )
    df[!, Kora.DAYS_COL] = fill(365.25, n)
    original = copy(df)
    Kora.train_test_split!(df, 3; rng=Xoshiro(42))
    train = df[df.class_train .> 0, :]
    test = df[df.class_test .> 0, :]
    blocks(d) = Set(Tuple.(eachrow(d[:, Kora.SPATIAL_PLOT_COLUMNS])))
    @test !isempty(train) && !isempty(test)
    @test isempty(intersect(blocks(train), blocks(test)))
    @test isempty(intersect(Set(train.colony_id), Set(test.colony_id)))
    @test length(union(blocks(train), blocks(test))) == 4
    Kora.train_test_split!(original, 3; rng=Xoshiro(42))
    @test df.class_train == original.class_train
    @test df.class_test == original.class_test
    @test all(isfinite, train.class_train_mean)
    @test all(isfinite, test.class_test_mean)

    @test_throws ArgumentError Kora.train_test_split!(select(original, Not(:plot)), 3)
    one_plot = original[original.habitat_type .== "flat", :]
    one_plot.plot .= "P1"
    @test_throws ArgumentError Kora.train_test_split!(one_plot, 3)
    missing_plot = copy(original)
    allowmissing!(missing_plot, :plot)
    missing_plot[1, :plot] = missing
    @test_throws ArgumentError Kora.train_test_split!(missing_plot, 3)
    crossed = copy(original)
    crossed[31, :colony_id] = crossed[1, :colony_id]
    @test_throws ArgumentError Kora.train_test_split!(crossed, 3)

    regional = select(original, Not(Kora.SPATIAL_PLOT_COLUMNS[2:end]))
    regional[!, :site_code] = repeat(["A", "B", "C", "D"], inner=30)
    expected_rng = Xoshiro(55)
    expected_sites = Kora.sample(expected_rng, unique(regional.site_code), 2; replace=false)
    Kora.train_test_split!(regional, 3; rng=Xoshiro(55))
    @test (regional.class_train .> 0) == (regional.site_code .∈ Ref(expected_sites))
end
