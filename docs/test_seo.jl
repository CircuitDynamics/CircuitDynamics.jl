using Test
using Documenter

include(joinpath(@__DIR__, "seo.jl"))
using .DocumentationSEO: STABLE_URL, SITE_DESCRIPTION, HTML_SIZE_LIMIT,
    escape_xml, page_url, write_api_redirects, write_crawler_files

@testset "Documentation crawler output" begin
    @test page_url(STABLE_URL, "index.html") == STABLE_URL
    @test page_url(STABLE_URL, "examples/rc/index.html") == STABLE_URL * "examples/rc/"
    @test page_url(STABLE_URL, "examples/rc.html") == STABLE_URL * "examples/rc.html"
    @test page_url(STABLE_URL, "examples\\rc\\index.html") == STABLE_URL * "examples/rc/"
    @test page_url(STABLE_URL, "index.html"; prettyurls=false) == STABLE_URL * "index.html"
    @test page_url(STABLE_URL, "examples/index.html"; prettyurls=false) ==
        STABLE_URL * "examples/index.html"
    @test escape_xml("&<>\"'") == "&amp;&lt;&gt;&quot;&apos;"
    @test HTML_SIZE_LIMIT == 300 * 1024

    for prettyurls in (false, true)
        @testset "prettyurls=$prettyurls" begin
            mktempdir() do root
                source = joinpath(root, "src")
                mkpath(joinpath(source, "examples"))
                mkpath(joinpath(source, "api"))
                write(joinpath(source, "index.md"), """
                    # Circuit simulation in Julia
                    ```@meta
                    Description = "Simulate RC circuits with Julia and SPICE netlists."
                    ```
                    See the [RC tutorial](examples/rc.md).
                    """)
                write(joinpath(source, "examples", "rc.md"), """
                    # RC transient analysis
                    An example circuit tutorial.
                    """)
                write(joinpath(source, "api.md"), """
                    # API reference
                    See [SPICE](api/spice.md).
                    """)
                write(joinpath(source, "api", "spice.md"), """
                    # SPICE API
                    ```@raw html
                    <details><summary id="CircuitDynamics.foo-Tuple{AbstractVector{&lt;:Real}}">Foo</summary></details>
                    <details><summary id="CircuitDynamics.foo-Tuple{AbstractVector{&lt;:Real}}">Foo overload</summary></details>
                    ```
                    """)
                makedocs(;
                    root, sitename="CircuitDynamics.jl", remotes=nothing,
                    format=Documenter.HTML(; prettyurls, canonical=STABLE_URL,
                        description=SITE_DESCRIPTION, disable_git=true,
                        repolink=nothing, inventory_version="0.1.0",
                        size_threshold=HTML_SIZE_LIMIT),
                    pages=["index.md", "examples/rc.md", "api.md", "api/spice.md"],
                )
                build = joinpath(root, "build")
                redirects = write_api_redirects(build; prettyurls)
                symbol = "CircuitDynamics.foo-Tuple{AbstractVector{&lt;:Real}}"
                target = prettyurls ? "spice/" : "api/spice.html"
                @test redirects == Dict(symbol => target)
                overview = joinpath(build, prettyurls ? "api/index.html" : "api.html")
                overview_html = read(overview, String)
                @test occursin("id=\"$symbol\" data-api-redirect href=\"$target#$symbol\"", overview_html)
                @test write_api_redirects(build; prettyurls) == redirects
                @test read(overview, String) == overview_html
                @test filesize(overview) <= HTML_SIZE_LIMIT
                urls = write_crawler_files(build; prettyurls)
                expected = sort([STABLE_URL * (prettyurls ? "" : "index.html"), STABLE_URL *
                    (prettyurls ? "examples/rc/" : "examples/rc.html"),
                    STABLE_URL * (prettyurls ? "api/" : "api.html"),
                    STABLE_URL * (prettyurls ? "api/spice/" : "api/spice.html")])
                @test urls == expected
                sitemap = read(joinpath(build, "sitemap.xml"), String)
                @test startswith(sitemap, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n")
                @test occursin("xmlns=\"http://www.sitemaps.org/schemas/sitemap/0.9\"", sitemap)
                @test count("<url><loc>", sitemap) == length(expected)
                for url in expected
                    @test occursin("<loc>$url</loc>", sitemap)
                end
                @test !occursin("search", sitemap)
                @test !occursin("/dev/", sitemap)
                @test read(joinpath(build, "robots.txt"), String) ==
                    "User-agent: *\nAllow: /\n\nSitemap: $(STABLE_URL)sitemap.xml\n"
                homepage = joinpath(build, "index.html")
                html = read(homepage, String)
                @test occursin("Simulate RC circuits with Julia and SPICE netlists.", html)
                @test occursin("property=\"og:description\"", html)
                @test occursin("property=\"og:url\" content=\"$(page_url(STABLE_URL, "index.html"; prettyurls))\"", html)
                write(homepage, replace(html, STABLE_URL => STABLE_URL * "wrong/"))
                @test_throws r"Canonical URL does not match" write_crawler_files(build; prettyurls)
                write(homepage, replace(html, "name=\"description\"" => "name=\"missing\""))
                @test_throws r"Missing static" write_crawler_files(build; prettyurls)
                write(homepage, replace(html,
                    "Simulate RC circuits with Julia and SPICE netlists." =>
                        "Documentation for CircuitDynamics.jl."))
                @test_throws r"generic description" write_crawler_files(build; prettyurls)
                write(homepage, html)
                mkpath(joinpath(build, "assets"))
                write(joinpath(build, "assets", "ignored.html"), "Not a documentation page")
                write(joinpath(build, "404.html"), "Not found")
                @test write_crawler_files(build; prettyurls) == expected
            end
        end
    end
    mktempdir() do root
        @test_throws r"homepage is missing" write_crawler_files(root)
    end
end
