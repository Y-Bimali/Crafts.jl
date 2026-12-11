@testset "vertexmergedform" begin
    VMF = Crafts.VertexMergedForm
    named(vertices) = [Crafts.SpeciesAtRotation.(v) for v in vertices]
    plain(vmf) = [Tuple.(v) for v in vmf.vertices]

    @testset "construction" begin
        vmf = VMF([[(1, 0), (5, 3)], [(2, 0), (3, 2)], [(4, 0)]], 4)
        @test vmf.nsites == 4
        @test vmf.vertices[1][2] == (species=5, rotation=3)

        @test plain(VMF(3, UnitSquare)) == [[(1, 0)], [(2, 0)], [(3, 0)]]
        @test VMF(3, UnitTriangle).nsites == 3

        @test_throws ArgumentError VMF([[(1, 0)]], 0)
        @test_throws ArgumentError VMF([[(1, 0)], Tuple{Int,Int}[]], 4)
        @test_throws ArgumentError VMF([[(1, 1)]], 4)
        @test_throws ArgumentError VMF([[(1, 0), (2, 4)]], 4)
        @test_throws ArgumentError VMF([[(1, 0), (2, -1)]], 4)
        @test_throws ArgumentError VMF([[(2, 0), (1, 1)]], 4)
        @test_throws ArgumentError VMF([[(1, 0), (1, 1)]], 4)
        @test_throws ArgumentError VMF([[(2, 0)], [(1, 0)]], 4)
        # The species have to be exactly 1:N.
        @test_throws ArgumentError VMF([[(1, 0)], [(3, 0)]], 4)
        @test_throws ArgumentError VMF([[(0, 0)], [(1, 0)]], 4)
        @test_throws ArgumentError VMF([[(1, 0), (2, 1)], [(4, 0)]], 4)
        @test isempty(VMF(Vector{Tuple{Int,Int}}[], 4).vertices)
    end

    @testset "equality and hashing" begin
        a = VMF([[(1, 0), (3, 3)], [(2, 0)]], 4)
        b = VMF([[(1, 0), (3, 3)], [(2, 0)]], 4)
        @test a == b
        @test hash(a) == hash(b)
        @test a != VMF([[(1, 0), (3, 2)], [(2, 0)]], 4)
        @test a != VMF([[(1, 0), (3, 3)], [(2, 0)]], 5)
        @test VMF(3, UnitSquare) != VMF(3, UnitTriangle)

        # The same form reached by merging in a different order.
        initial = VMF(3, UnitSquare)
        viafirst = Crafts.merge_vertices(Crafts.merge_vertices(initial, 1, 2, 1), 1, 2, 2)
        vialast = Crafts.merge_vertices(Crafts.merge_vertices(initial, 2, 3, 1), 1, 2, 1)
        @test viafirst == vialast
        @test hash(viafirst) == hash(vialast)

        # Usable as keys, found by contents rather than by identity.
        @test Dict(a => 1)[b] == 1
        @test length(Set([a, b, viafirst, vialast])) == 2
    end

    @testset "merge_vertices" begin
        vmf = VMF([[(1, 0), (5, 3)], [(2, 0), (3, 2)], [(4, 0)]], 4)
        merged = Crafts.merge_vertices(vmf, 1, 2, 2)
        @test merged.vertices == named([[(1, 0), (2, 2), (3, 0), (5, 3)], [(4, 0)]])
        @test merged.nsites == 4

        # Vertices after the dropped one move up, keeping their order.
        @test plain(Crafts.merge_vertices(VMF(4, UnitSquare), 2, 4, 3)) == [[(1, 0)], [(2, 0), (4, 3)], [(3, 0)]]
        # Rotations wrap around the number of sites.
        @test plain(Crafts.merge_vertices(VMF(2, UnitTriangle), 1, 2, 5)) == [[(1, 0), (2, 2)]]

        @test_throws ArgumentError Crafts.merge_vertices(vmf, 2, 1, 0)
        @test_throws ArgumentError Crafts.merge_vertices(vmf, 2, 2, 0)
    end

    @testset "isdescendable" begin
        # Against brute force: every form reachable from the initial one, and for each the forms
        # reachable from it by one or more merges.
        for species in (UnitSquare, UnitTriangle)
            n = nsites(species)
            initial = VMF(4, species)
            forms = Dict(plain(initial) => initial)
            children = Dict{Any,Vector{Any}}()
            frontier = [initial]
            while !isempty(frontier)
                next = typeof(initial)[]
                for f in frontier
                    m = length(f.vertices)
                    kids = children[plain(f)] = Any[]
                    for i in 1:m, j in i+1:m, Δψ in 0:n-1
                        c = Crafts.merge_vertices(f, i, j, Δψ)
                        push!(kids, plain(c))
                        haskey(forms, plain(c)) || (forms[plain(c)] = c; push!(next, c))
                    end
                end
                frontier = next
            end

            reachable = Dict{Any,Set{Any}}()
            function descendants(k)
                haskey(reachable, k) && return reachable[k]
                s = Set{Any}()
                for c in children[k]
                    push!(s, c)
                    union!(s, descendants(c))
                end
                return reachable[k] = s
            end

            @test all(Crafts.isdescendable(a, b) == (ka ∈ descendants(kb)) for (kb, b) in forms, (ka, a) in forms)

            # An AncestorSet answers as `isdescendable` against each of its forms would, for every
            # form against sets of every size.
            all_forms = collect(values(forms))
            for nset in (1, 3, 10, length(all_forms))
                set = Crafts.AncestorSet()
                foreach(b -> push!(set, b), all_forms[1:nset])
                @test length(set) == nset
                @test all(Crafts.hasancestor(set, a) == any(b -> Crafts.isdescendable(a, b), all_forms[1:nset])
                          for a in all_forms)
            end
        end

        # The pair mask: a bit for each pair sharing a vertex, placed by species alone.
        @test Crafts.pairmask(VMF(3, UnitSquare)) == 0
        @test Crafts.pairmask(VMF([[(1, 0), (2, 1)], [(3, 0)]], 4)) == UInt128(1)
        @test Crafts.pairmask(VMF([[(1, 0), (3, 1)], [(2, 0)]], 4)) == UInt128(1) << 1
        @test Crafts.pairmask(VMF([[(1, 0), (2, 1), (3, 2)]], 4)) == UInt128(0b111)
        @test Crafts.pairmask(VMF([[(1, 0)], [(2, 0)], [(3, 0), (4, 1)]], 4)) == UInt128(1) << 5
        @test count_ones(Crafts.pairmask(VMF([[(s, 0) for s in 1:16]], 4))) == 120
        @test_throws ArgumentError Crafts.pairmask(VMF([[(s, 0) for s in 1:17]], 4))

        # Past 16 species, and with species 16 itself, sets fall back to or still agree with
        # `isdescendable`.
        for N in (16, 17)
            initial = VMF(N, UnitSquare)
            b = Crafts.merge_vertices(initial, 1, N, 1)
            set = push!(Crafts.AncestorSet(), b)
            @test Crafts.hasancestor(set, Crafts.merge_vertices(b, 2, 3, 0))
            @test !Crafts.hasancestor(set, Crafts.merge_vertices(initial, 1, N, 2))
            @test !Crafts.hasancestor(set, b)
            @test Crafts.hasancestor(set, Crafts.merge_vertices(Crafts.merge_vertices(initial, 2, 3, 0), 1, N - 1, 1))
        end

        # Past 16 species, sets of random forms answer as `isdescendable` does, with pairs in every word
        # (species 12 with 10 is bit 64, the first of the second word) and descendants made by merging
        # forms of the set further.
        rng = Random.MersenneTwister(7)
        randmerge(f) = (m = length(f.vertices); i = rand(rng, 1:m-1);
                        Crafts.merge_vertices(f, i, rand(rng, i+1:m), rand(rng, 0:3)))
        for N in (17, 24, 30)
            initial = VMF(N, UnitSquare)
            @test Crafts._pairwords(Crafts.merge_vertices(initial, 10, 12, 0), Crafts._nwords(N))[2] == 1
            bases = [foldl((f, _) -> randmerge(f), 1:rand(rng, 1:N÷2); init=initial) for _ in 1:40]
            queries = [[foldl((f, _) -> randmerge(f), 1:rand(rng, 1:4); init=b) for b in bases];
                       [foldl((f, _) -> randmerge(f), 1:rand(rng, 1:N-2); init=initial) for _ in 1:200]; bases]
            set = Crafts.AncestorSet()
            foreach(b -> push!(set, b), bases)
            @test isempty(set.masks) && length(set.words) == 40 * Crafts._nwords(N)
            @test all(Crafts.hasancestor(set, a) == any(b -> Crafts.isdescendable(a, b), bases) for a in queries)
            @test count(a -> Crafts.hasancestor(set, a), queries) > 40
        end

        # A projection keeps the listed species, renumbered in the order given, each vertex turned to
        # start at rotation zero.
        f = VMF([[(1, 0), (3, 1), (5, 2)], [(2, 0), (4, 3)]], 4)
        @test Crafts.project_form(f, [1, 2, 3]) == VMF([[(1, 0), (3, 1)], [(2, 0)]], 4)
        @test Crafts.project_form(f, [3, 4, 5]) == VMF([[(1, 0), (3, 1)], [(2, 0)]], 4)
        @test Crafts.project_form(f, [5, 4, 3]) == VMF([[(1, 0), (3, 3)], [(2, 0)]], 4)
        @test Crafts.project_form(f, [4, 2]) == VMF([[(1, 0), (2, 1)]], 4)
        @test Crafts.project_form(f, 1:5) == f
        @test_throws ArgumentError Crafts.project_form(f, [1, 1])
        # Projecting commutes with merging species that are both kept.
        g = Crafts.merge_vertices(f, 1, 2, 1)
        @test Crafts.project_form(g, [1, 2, 3]) == Crafts.merge_vertices(Crafts.project_form(f, [1, 2, 3]), 1, 2, 1)

        # Forms of other species or sites have no ancestor in a set, and cannot join it.
        set = push!(Crafts.AncestorSet(), VMF(3, UnitSquare))
        @test !Crafts.hasancestor(Crafts.AncestorSet(), VMF([[(1, 0), (2, 1)]], 4))
        @test !Crafts.hasancestor(set, VMF([[(1, 0), (2, 1)]], 4))
        @test !Crafts.hasancestor(set, VMF([[(1, 0), (2, 1)], [(3, 0)]], 3))
        @test Crafts.hasancestor(set, VMF([[(1, 0), (2, 1)], [(3, 0)]], 4))
        @test_throws ArgumentError push!(set, VMF(4, UnitSquare))
        @test_throws ArgumentError push!(set, VMF(3, UnitTriangle))

        a = VMF([[(1, 0), (2, 1)]], 4)
        b = VMF(2, UnitSquare)
        @test Crafts.isdescendable(a, b)
        @test !Crafts.isdescendable(b, a)
        # Strict: a form is not its own descendant.
        @test !Crafts.isdescendable(b, b)
        # Same grouping, but species 2 sits at a different rotation relative to species 1.
        c = VMF([[(1, 0), (2, 1)], [(3, 0)]], 4)
        @test Crafts.isdescendable(VMF([[(1, 0), (2, 1), (3, 2)]], 4), c)
        @test !Crafts.isdescendable(VMF([[(1, 0), (2, 2), (3, 2)]], 4), c)
        # A different number of sites, or of initial species.
        @test !Crafts.isdescendable(a, VMF(2, UnitTriangle))
        @test !Crafts.isdescendable(a, VMF(3, UnitSquare))
    end

    ### Isomorphic rule sets for the maps: two generations of merges of the 2x2 block of four distinct
    ### squares from the bindingruledesign tests, built alongside their forms.
    n = nsites(UnitSquare)
    rules = BindingRules([1 2 2 4; 2 3 3 1; 3 4 4 2; 4 1 1 3], UnitSquare)
    systems = [(rules, VMF(4, UnitSquare))]
    generation = copy(systems)
    for _ in 1:2
        generation = [(Crafts.merge_species(r, i, j, Δψ), Crafts.merge_vertices(v, i, j, Δψ))
                      for (r, v) in generation for i in 1:nspecies(r) for j in i+1:nspecies(r) for Δψ in 0:n-1]
        append!(systems, generation)
    end
    graphs = [graphrep(r) for (r, _) in systems]
    perms = [Crafts.canonize!(g) for g in graphs]
    getmap(a, b) = Crafts.get_map_from_perm(systems[a][2], systems[b][2], perms[a], perms[b])
    identity_map(m) = [(vertex=k, rotation=0) for k in 1:m]

    # Bonds as (species, site, species, site), one color per site.
    function bondset(r)
        imat = interactionmatrix(r)
        return Set((divrem(c1 - 1, n) .+ 1..., divrem(c2 - 1, n) .+ 1...)
                   for c1 in axes(imat, 1), c2 in axes(imat, 2) if imat[c1, c2])
    end
    bondsets = [bondset(r) for (r, _) in systems]

    # Whether `mp`, taking vertices of the rule set with bonds `bonds_b` to those of the one with bonds
    # `bonds_a`, is a bijection on vertices carrying the first set of bonds onto the second. Site k' of x
    # is site k' - z of y.
    function maps_bonds(mp, bonds_a, bonds_b)
        sort([e.vertex for e in mp]) == 1:length(mp) || return false
        f(x, k) = (mp[x].vertex, mod1(k - mp[x].rotation, n))
        return Set((f(s1, k1)..., f(s2, k2)...) for (s1, k1, s2, k2) in bonds_b) == bonds_a
    end

    pairs = [(a, b) for a in eachindex(systems), b in eachindex(systems) if graphs[a] == graphs[b] && a != b]

    @testset "get_map_from_perm" begin
        @test !isempty(pairs)
        @test all(maps_bonds(getmap(a, b), bondsets[a], bondsets[b]) for (a, b) in pairs)

        @test getmap(1, 1) == identity_map(4)

        @test_throws ArgumentError getmap(1, 2)
        @test_throws ArgumentError Crafts.get_map_from_perm(systems[1][2], VMF(4, UnitTriangle), perms[1], perms[1])
    end

    @testset "apply_symmetry" begin
        # The 2x2 block: 2 left of 1, 3 above 2, 4 right of 3, so 1 bottom right, 2 bottom left, 3 top
        # left and 4 top right. A quarter turn counterclockwise sends 1 onto 4, 2 onto 1, 3 onto 2 and 4
        # onto 3, each site landing one site back; the half turn swaps the diagonals, two sites back;
        # and the flip about the vertical axis swaps the columns, reversing the site cycle.
        G = Crafts.TargetSymmetry
        quarter = G([4, 1, 2, 3], fill(1, 4), false)
        half = G([3, 4, 1, 2], fill(2, 4), false)
        flip = G([2, 1, 4, 3], fill(0, 4), true)
        id = G(collect(1:4), fill(0, 4), false)

        # Every form of the two generations goes to a form among them whose rules are the same up to
        # relabeling, or are the mirror image for the flip.
        formsof = Dict(v => r for (r, v) in systems)
        forms(r) = Crafts._canonicalforms(r)
        ncarried = 0
        for (r, v) in systems, g in (quarter, half, flip)
            w = Crafts.apply_symmetry(g, v)
            @test haskey(formsof, w)
            haskey(formsof, w) || continue
            @test first(forms(formsof[w])) == forms(r)[g.flip ? 2 : 1]
            ncarried += 1
        end
        @test ncarried == 3 * length(systems)

        # Fusing the two bottom squares, 2 a quarter turn round: the half turn fuses the two top ones
        # instead, 3 taking the place of 1 and 4 that of 2, so at the same relative turn, and applying
        # it twice comes back.
        v = VMF([[(1, 0), (2, 1)], [(3, 0)], [(4, 0)]], 4)
        @test Crafts.apply_symmetry(half, v) == VMF([[(1, 0)], [(2, 0)], [(3, 0), (4, 1)]], 4)
        @test Crafts.apply_symmetry(half, Crafts.apply_symmetry(half, v)) == v
        @test Crafts.apply_symmetry(id, v) == v

        # The orbit under the quarter turns, the identity first, and its smallest form.
        turns = [id, quarter, half, G([2, 3, 4, 1], fill(3, 4), false)]
        o = Crafts.orbit(v, turns)
        @test first(o) == v
        @test allunique(o) && length(o) == 4
        @test all(Crafts.orbit(w, turns) ⊆ o for w in o)
        @test minimum(o) == first(sort(o)) && all(minimum(o) <= w for w in o)
        @test !(v < v) && (v < Crafts.apply_symmetry(half, v)) != (Crafts.apply_symmetry(half, v) < v)

        @test_throws ArgumentError Crafts.apply_symmetry(id, VMF(3, UnitSquare))
    end
end
