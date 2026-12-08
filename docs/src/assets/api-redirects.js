function followLegacyAPIFragment() {
    if (!location.hash) return;
    let id;
    try {
        id = decodeURIComponent(location.hash.slice(1));
    } catch (error) {
        if (!(error instanceof URIError)) throw error;
        console.warn("Cannot follow malformed API fragment:", location.hash);
        return;
    }
    const link = document.getElementById(id);
    if (link && link.hasAttribute("data-api-redirect")) {
        location.replace(link.href);
    }
}

document.addEventListener("DOMContentLoaded", followLegacyAPIFragment);
window.addEventListener("hashchange", followLegacyAPIFragment);
