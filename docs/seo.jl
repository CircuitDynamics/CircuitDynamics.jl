module DocumentationSEO

# Canonical documentation location: canonical links, og:url, the sitemap and the
# generated robots.txt all derive from this one URL. It points to `dev/` because
# `stable/` exists only after the first tagged release; switch it to
# "https://circuitdynamics.github.io/CircuitDynamics.jl/stable/" then (see docs/README.md).
const CANONICAL_URL = "https://circuitdynamics.github.io/CircuitDynamics.jl/dev/"
const SITE_DESCRIPTION = "CircuitDynamics.jl: Julia circuit and RF simulation with SPICE netlists, nonlinear device models, DC, AC, transient analysis, and harmonic balance."
const HTML_SIZE_LIMIT = 300 * 1024

escape_xml(text) = replace(text, '&' => "&amp;", '<' => "&lt;", '>' => "&gt;",
    '"' => "&quot;", '\'' => "&apos;")

function page_path(relative; prettyurls=true)
    path = replace(relative, '\\' => '/')
    if prettyurls && path == "index.html"
        path = ""
    elseif prettyurls && endswith(path, "/index.html")
        path = chop(path; tail=length("index.html"))
    end
    return path
end

function page_url(canonical, relative; prettyurls=true)
    return rstrip(canonical, '/') * "/" * page_path(relative; prettyurls)
end

# Packages in this repository documented in this manual whose API was split out of
# CircuitDynamics. Their symbol anchors (for example `RFNetworks.Network` or
# `SuperconductingDevices.Nanowire`) also answer to the `CircuitDynamics.` anchors
# the same symbols had before the split, so existing links keep working.
const SPLIT_API_MODULES = ("RFNetworks", "SuperconductingDevices")
const MOVED_ANCHORS = r"<!-- BEGIN MOVED API ANCHORS -->.*?<!-- END MOVED API ANCHORS -->\n?"s

function write_api_redirects(build; prettyurls=true)
    overview = joinpath(build, prettyurls ? "api/index.html" : "api.html")
    isfile(overview) || error("API overview is missing: $overview")
    targets = Dict{String,String}()    # CircuitDynamics anchor => topic page
    fragments = Dict{String,String}()  # CircuitDynamics anchor => anchor on that page
    prefixes = join(("CircuitDynamics", SPLIT_API_MODULES...), "|")
    anchor = Regex("\\bid=\"((?:$prefixes)\\.[^\"]+)\"")
    for (directory, _, files) in walkdir(joinpath(build, "api")), file in files
        endswith(file, ".html") || continue
        path = joinpath(directory, file)
        path == overview && continue
        relative = page_path(relpath(path, dirname(overview)); prettyurls)
        html = replace(read(path, String), MOVED_ANCHORS => "")
        moved = Dict{String,String}()
        for id in eachmatch(anchor, html)
            actual = id[1]
            name = last(split(actual, '.'; limit=2))
            name in SPLIT_API_MODULES && continue  # module docstring, not a moved symbol
            legacy = "CircuitDynamics." * name
            haskey(targets, legacy) && targets[legacy] != relative &&
                error("API symbol anchor appears on different topic pages: $legacy")
            targets[legacy] = relative
            if legacy == actual
                fragments[legacy] = actual
            else
                get!(fragments, legacy, actual)
                moved[legacy] = actual
            end
        end
        filter!(entry -> !occursin("id=\"$(first(entry))\"", html), moved)
        if !isempty(moved)
            occursin("</article>", html) || error("API page has no article: $path")
            aliases = sprint() do io
                print(io, "<!-- BEGIN MOVED API ANCHORS --><div hidden>")
                for (legacy, actual) in sort!(collect(moved); by=first)
                    print(io, "<a id=\"$legacy\" data-api-redirect href=\"#$actual\"></a>")
                end
                println(io, "</div><!-- END MOVED API ANCHORS -->")
            end
            html = replace(html, "</article>" => aliases * "</article>"; count=1)
            sizeof(html) <= HTML_SIZE_LIMIT || error("Moved API anchors exceed the HTML size limit in $path")
        end
        write(path, html)
    end
    isempty(targets) && error("No API symbol anchors found in $build")
    links = sprint() do io
        println(io, "<!-- BEGIN LEGACY API LINKS -->")
        println(io, "<details><summary>Moved API symbol links</summary>")
        println(io, "<p>Existing symbol bookmarks now lead to these topic pages.</p><ul>")
        for (id, target) in sort!(collect(targets); by=first)
            # IDs are already HTML-escaped by Documenter; preserve them verbatim.
            println(io, "<li><a id=\"$id\" data-api-redirect href=\"$target#$(fragments[id])\">$id</a></li>")
        end
        println(io, "</ul></details><!-- END LEGACY API LINKS -->")
    end
    html = replace(read(overview, String),
        r"<!-- BEGIN LEGACY API LINKS -->.*?<!-- END LEGACY API LINKS -->\n?"s => "")
    occursin("</article>", html) || error("API overview has no article: $overview")
    html = replace(html, "</article>" => links * "</article>"; count=1)
    sizeof(html) <= HTML_SIZE_LIMIT || error("API compatibility links exceed the HTML size limit")
    write(overview, html)
    return targets
end

function write_crawler_files(build; canonical=CANONICAL_URL, prettyurls=true)
    isfile(joinpath(build, "index.html")) || error("Documentation homepage is missing: $build")
    urls = String[]
    for (directory, _, files) in walkdir(build), file in files
        endswith(file, ".html") || continue
        relative = replace(relpath(joinpath(directory, file), build), '\\' => '/')
        startswith(relative, "assets/") && continue
        relative in ("search.html", "search/index.html", "404.html") && continue
        url = page_url(canonical, relative; prettyurls)
        html = read(joinpath(directory, file), String)
        # Match the emitted head, not JavaScript that a crawler may never execute.
        head = match(r"<head\b[^>]*>(.*?)</head>"s, html)
        isnothing(head) && error("Missing HTML head in $relative")
        canonical_tags = collect(eachmatch(r"<link\b[^>]*\brel=\"canonical\"[^>]*>", head[1]))
        length(canonical_tags) == 1 || error("Expected one canonical link in $relative")
        occursin("href=\"$(escape_xml(url))\"", only(canonical_tags).match) ||
            error("Canonical URL does not match the output route in $relative: $url")
        for attribute in ("name=\"description\"", "property=\"og:title\"",
                "property=\"og:description\"", "property=\"og:url\"")
            tag = match(Regex("<meta\\b[^>]*$attribute[^>]*\\bcontent=\"([^\"]+)\"[^>]*>"), head[1])
            isnothing(tag) && error("Missing static $attribute metadata in $relative")
            startswith(tag[1], "Documentation for ") &&
                error("Replace the generic description in $relative")
        end
        push!(urls, url)
    end
    sort!(urls)
    length(unique(urls)) == length(urls) || error("Duplicate canonical documentation URLs")
    open(joinpath(build, "sitemap.xml"), "w") do io
        println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
        println(io, "<urlset xmlns=\"http://www.sitemaps.org/schemas/sitemap/0.9\">")
        for url in urls
            println(io, "  <url><loc>", escape_xml(url), "</loc></url>")
        end
        println(io, "</urlset>")
    end
    write(joinpath(build, "robots.txt"),
        "User-agent: *\nAllow: /\n\nSitemap: $(rstrip(canonical, '/'))/sitemap.xml\n")
    return urls
end

"""
    write_icon_links(build)

Add the scalable and platform icons next to the favicon link that Documenter
emits on every page: an SVG icon, a 32 px PNG, the 180 px Apple touch icon and
the web manifest. Relative paths follow the page's own favicon link, so the
links are correct for pretty and plain URLs and at every directory depth.
Idempotent; returns the number of pages updated.
"""
function write_icon_links(build)
    updated = 0
    for (directory, _, files) in walkdir(build), file in files
        endswith(file, ".html") || continue
        path = joinpath(directory, file)
        relative = replace(relpath(path, build), '\\' => '/')
        startswith(relative, "assets/") && continue
        html = read(path, String)
        occursin("assets/favicon.svg", html) && continue
        favicon = match(r"<link\b[^>]*\bhref=\"([^\"]*)assets/favicon\.ico\"[^>]*>", html)
        if isnothing(favicon)
            occursin("<head", html) && error("Missing favicon link in $relative")
            continue
        end
        prefix = favicon[1]
        icons = string(favicon.match,
            "<link href=\"", prefix, "assets/favicon.svg\" rel=\"icon\" type=\"image/svg+xml\"/>",
            "<link href=\"", prefix, "assets/favicon-32.png\" rel=\"icon\" type=\"image/png\" sizes=\"32x32\"/>",
            "<link href=\"", prefix, "assets/favicon-180.png\" rel=\"apple-touch-icon\" sizes=\"180x180\"/>",
            "<link href=\"", prefix, "assets/site.webmanifest\" rel=\"manifest\"/>")
        write(path, replace(html, favicon.match => icons; count=1))
        updated += 1
    end
    return updated
end

end
