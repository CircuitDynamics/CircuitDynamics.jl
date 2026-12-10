using Test
using Documenter

include(joinpath(@__DIR__, "seo.jl"))
using .DocumentationSEO: CANONICAL_URL, SITE_DESCRIPTION, HTML_SIZE_LIMIT,
    escape_xml, page_url, write_api_redirects, write_crawler_files, write_icon_links

const DOCS_ROOT = "https://circuitdynamics.github.io/CircuitDynamics.jl/"
# Version alias that must never appear in the generated crawler files.
const OTHER_VERSION = endswith(CANONICAL_URL, "/dev/") ? "/stable/" : "/dev/"

@testset "Documentation crawler output" begin
    # The canonical base is one version alias of the GitHub Pages project site.
    @test CANONICAL_URL in (DOCS_ROOT * "dev/", DOCS_ROOT * "stable/")
    @test page_url(CANONICAL_URL, "index.html") == CANONICAL_URL
    @test page_url(CANONICAL_URL, "examples/rc/index.html") == CANONICAL_URL * "examples/rc/"
    @test page_url(CANONICAL_URL, "examples/rc.html") == CANONICAL_URL * "examples/rc.html"
    @test page_url(CANONICAL_URL, "examples\\rc\\index.html") == CANONICAL_URL * "examples/rc/"
    @test page_url(CANONICAL_URL, "index.html"; prettyurls=false) == CANONICAL_URL * "index.html"
    @test page_url(CANONICAL_URL, "examples/index.html"; prettyurls=false) ==
        CANONICAL_URL * "examples/index.html"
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
                    <details><summary id="RFNetworks.bar">Bar</summary></details>
                    ```
                    """)
                makedocs(;
                    root, sitename="CircuitDynamics.jl", remotes=nothing,
                    format=Documenter.HTML(; prettyurls, canonical=CANONICAL_URL,
                        description=SITE_DESCRIPTION, disable_git=true,
                        repolink=nothing, inventory_version="0.1.0",
                        size_threshold=HTML_SIZE_LIMIT),
                    pages=["index.md", "examples/rc.md", "api.md", "api/spice.md"],
                )
                build = joinpath(root, "build")
                redirects = write_api_redirects(build; prettyurls)
                symbol = "CircuitDynamics.foo-Tuple{AbstractVector{&lt;:Real}}"
                target = prettyurls ? "spice/" : "api/spice.html"
                @test redirects == Dict(symbol => target, "CircuitDynamics.bar" => target)
                overview = joinpath(build, prettyurls ? "api/index.html" : "api.html")
                overview_html = read(overview, String)
                @test occursin("id=\"$symbol\" data-api-redirect href=\"$target#$symbol\"", overview_html)
                # Symbols re-exported from RFNetworks keep their former CircuitDynamics anchors.
                @test occursin("id=\"CircuitDynamics.bar\" data-api-redirect href=\"$target#RFNetworks.bar\"",
                               overview_html)
                topic = joinpath(build, prettyurls ? "api/spice/index.html" : "api/spice.html")
                topic_html = read(topic, String)
                @test occursin("id=\"CircuitDynamics.bar\" data-api-redirect href=\"#RFNetworks.bar\"", topic_html)
                @test write_api_redirects(build; prettyurls) == redirects
                @test read(overview, String) == overview_html
                @test read(topic, String) == topic_html
                @test filesize(overview) <= HTML_SIZE_LIMIT
                urls = write_crawler_files(build; prettyurls)
                expected = sort([CANONICAL_URL * (prettyurls ? "" : "index.html"), CANONICAL_URL *
                    (prettyurls ? "examples/rc/" : "examples/rc.html"),
                    CANONICAL_URL * (prettyurls ? "api/" : "api.html"),
                    CANONICAL_URL * (prettyurls ? "api/spice/" : "api/spice.html")])
                @test urls == expected
                @test all(url -> startswith(url, CANONICAL_URL), urls)
                sitemap = read(joinpath(build, "sitemap.xml"), String)
                @test startswith(sitemap, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n")
                @test occursin("xmlns=\"http://www.sitemaps.org/schemas/sitemap/0.9\"", sitemap)
                @test count("<url><loc>", sitemap) == length(expected)
                for url in expected
                    @test occursin("<loc>$url</loc>", sitemap)
                end
                @test !occursin("search", sitemap)
                @test !occursin(OTHER_VERSION, sitemap)
                @test count("<loc>$(DOCS_ROOT)", sitemap) == length(expected)
                robots = read(joinpath(build, "robots.txt"), String)
                @test robots == "User-agent: *\nAllow: /\n\nSitemap: $(CANONICAL_URL)sitemap.xml\n"
                @test !occursin(OTHER_VERSION, robots)
                homepage = joinpath(build, "index.html")
                html = read(homepage, String)
                @test occursin("Simulate RC circuits with Julia and SPICE netlists.", html)
                @test occursin("property=\"og:description\"", html)
                @test occursin("property=\"og:url\" content=\"$(page_url(CANONICAL_URL, "index.html"; prettyurls))\"", html)
                write(homepage, replace(html, CANONICAL_URL => CANONICAL_URL * "wrong/"))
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

@testset "Favicon and platform icon links" begin
    mktempdir() do build
        favicon(prefix) = """<link href="$(prefix)assets/favicon.ico" rel="icon" type="image/x-icon" sizes="16x16 32x32"/>"""
        page(prefix) = "<html><head><title>t</title>$(favicon(prefix))</head><body></body></html>"
        write(joinpath(build, "index.html"), page(""))
        mkpath(joinpath(build, "examples", "rc"))
        write(joinpath(build, "examples", "rc", "index.html"), page("../../"))
        mkpath(joinpath(build, "assets"))
        write(joinpath(build, "assets", "ignored.html"), "<html><head></head></html>")
        @test write_icon_links(build) == 2
        home = read(joinpath(build, "index.html"), String)
        nested = read(joinpath(build, "examples", "rc", "index.html"), String)
        for (html, prefix) in ((home, ""), (nested, "../../"))
            @test occursin(favicon(prefix), html)
            @test occursin("href=\"$(prefix)assets/favicon.svg\" rel=\"icon\" type=\"image/svg+xml\"", html)
            @test occursin("href=\"$(prefix)assets/favicon-32.png\" rel=\"icon\" type=\"image/png\" sizes=\"32x32\"", html)
            @test occursin("href=\"$(prefix)assets/favicon-180.png\" rel=\"apple-touch-icon\"", html)
            @test occursin("href=\"$(prefix)assets/site.webmanifest\" rel=\"manifest\"", html)
        end
        @test write_icon_links(build) == 0                  # idempotent
        @test read(joinpath(build, "index.html"), String) == home
        write(joinpath(build, "broken.html"), "<html><head><title>t</title></head></html>")
        @test_throws r"Missing favicon link" write_icon_links(build)
    end
    assets = joinpath(@__DIR__, "src", "assets")
    for file in ("favicon.ico", "favicon.svg", "favicon-32.png", "favicon-180.png", "favicon-512.png",
                 "site.webmanifest")
        @test isfile(joinpath(assets, file))
    end
    manifest = read(joinpath(assets, "site.webmanifest"), String)
    for icon in eachmatch(r"\"src\": \"([^\"]+)\"", manifest)
        @test isfile(joinpath(assets, icon[1]))
    end
end

