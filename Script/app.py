"""
ForestWatch Edo - Story + Dashboard (Streamlit)
Run:  streamlit run app.py
Reads the files written by edo_forest_analysis.py from ./data
Optional: data/hotspot_grid.geojson (from the Drive export), assets/before.png + assets/after.png
"""
import copy
import json
from pathlib import Path

import folium
import pandas as pd
import plotly.express as px
import streamlit as st
from branca.colormap import linear
from streamlit_folium import st_folium

try:
    from streamlit_image_comparison import image_comparison
    HAS_COMPARE = True
except ImportError:
    HAS_COMPARE = False

ROOT = Path(__file__).parent
DATA = ROOT / "data"
ASSETS = ROOT / "assets"
ESRI = "https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}"

st.set_page_config(page_title="ForestWatch Edo", page_icon="🌳", layout="wide")


# ------------------------------------------------------------------ data
@st.cache_data
def load_data():
    summary = pd.read_csv(DATA / "lga_summary.csv")
    yearly = pd.read_csv(DATA / "loss_by_year.csv")
    geo = json.loads((DATA / "lga_summary.geojson").read_text())
    grid_path = DATA / "hotspot_grid.geojson"
    grid = json.loads(grid_path.read_text()) if grid_path.exists() else None
    meta_path = DATA / "run_metadata.json"
    meta = json.loads(meta_path.read_text()) if meta_path.exists() else {}
    return summary, yearly, geo, grid, meta


@st.cache_data
def load_v2():
    """Outputs of edo_story_layers.py and edo_hotspot_trends.py (optional)."""
    pa_path, tr_path, sm_path = DATA / "protected_area_stats.csv", DATA / "lga_trends.csv", DATA / "hotspot_trends_summary.json"
    pa = pd.read_csv(pa_path) if pa_path.exists() else None
    if pa is not None:
        pa = (pa[pa["DESIG_ENG"] != "Game Reserve"].sort_values("area_ha", ascending=False)
              .drop_duplicates(["NAME", "DESIG_ENG"]).sort_values("loss_recent_ha", ascending=False))
    trends = pd.read_csv(tr_path) if tr_path.exists() else None
    smry = json.loads(sm_path.read_text()) if sm_path.exists() else None
    return pa, trends, smry


try:
    summary, yearly, geo, grid, meta = load_data()
    pa_stats, lga_trends, v2 = load_v2()
except FileNotFoundError:
    st.error("Data files not found. Run `python edo_forest_analysis.py --project YOUR_PROJECT` first "
             "so that ./data contains lga_summary.csv, loss_by_year.csv and lga_summary.geojson.")
    st.stop()

YEAR_MIN, YEAR_MAX = int(yearly["year"].min()), int(yearly["year"].max())


# ------------------------------------------------------------------ helpers
def fmt_ha(x: float) -> str:
    return f"{x:,.0f} ha"


def build_map(values: dict, label: str, grid_geo=None, grid_min: float = 0.0, height_zoom: int = 8):
    m = folium.Map(location=[6.55, 5.95], zoom_start=height_zoom, tiles="CartoDB positron", control_scale=True)
    folium.TileLayer(ESRI, attr="Esri World Imagery", name="Satellite").add_to(m)

    vmax = max(values.values()) if values else 1.0
    vmax = vmax if vmax > 0 else 1.0
    cmap = linear.YlOrRd_09.scale(0, vmax)
    cmap.caption = label

    g = copy.deepcopy(geo)
    for f in g["features"]:
        f["properties"]["value"] = round(float(values.get(f["properties"]["lga"], 0.0)), 1)

    folium.GeoJson(
        g,
        name="LGAs",
        style_function=lambda f: {
            "fillColor": cmap(f["properties"]["value"]), "color": "#333", "weight": 0.8, "fillOpacity": 0.75,
        },
        tooltip=folium.GeoJsonTooltip(fields=["lga", "value"], aliases=["LGA", label]),
    ).add_to(m)
    cmap.add_to(m)

    if grid_geo is not None:
        cells = [f for f in grid_geo["features"] if f["properties"].get("loss_ha", 0) >= grid_min]
        if cells:
            gmax = max(f["properties"]["loss_ha"] for f in cells)
            gmap = linear.Reds_09.scale(0, gmax)
            folium.GeoJson(
                {"type": "FeatureCollection", "features": cells},
                name="Hotspot grid (~2 km)",
                style_function=lambda f: {
                    "fillColor": gmap(f["properties"]["loss_ha"]), "color": "none", "fillOpacity": 0.65,
                },
                tooltip=folium.GeoJsonTooltip(fields=["loss_ha"], aliases=["Loss (ha)"]),
                show=False,
            ).add_to(m)
    folium.LayerControl(collapsed=False).add_to(m)
    return m


def lga_values(df: pd.DataFrame) -> dict:
    return df.groupby("lga")["loss_ha"].sum().to_dict()


# ------------------------------------------------------------------ sidebar
st.sidebar.title("🌳 ForestWatch Edo")
page = st.sidebar.radio("View", ["Story", "Dashboard"], label_visibility="collapsed")
st.sidebar.caption("Early detection of forest-cover loss in Edo State, Nigeria, using satellite data.")
st.sidebar.markdown("---")
st.sidebar.caption(
    "Data: Hansen/UMD/Google/USGS/NASA Global Forest Change, Sentinel-2, RADD alerts (Sentinel-1). "
    "'Tree cover loss' includes plantation harvest and fire; it is not identical to deforestation."
)
if meta:
    st.sidebar.caption(f"Analysis run: {meta.get('run_utc', 'n/a')}")


# ------------------------------------------------------------------ STORY
if page == "Story":
    total_loss = yearly["loss_ha"].sum()
    forest_2000 = summary["forest_2000_ha"].sum()
    pct = 100 * total_loss / forest_2000 if forest_2000 else 0
    by_year = yearly.groupby("year")["loss_ha"].sum()
    peak_year, peak_val = int(by_year.idxmax()), float(by_year.max())
    top = summary.sort_values("loss_total_ha", ascending=False).iloc[0]

    st.title("Where is Edo's forest going?")
    st.markdown(f"##### Satellite evidence of forest-cover loss in Edo State, {YEAR_MIN}-{YEAR_MAX}")
    c1, c2, c3 = st.columns(3)
    c1.metric("Forest lost since 2000", fmt_ha(total_loss))
    c2.metric("Share of the 2000 forest", f"{pct:.1f}%")
    c3.metric("Peak loss year", f"{peak_year}", f"{peak_val:,.0f} ha")

    st.markdown("---")
    st.header("1. The baseline")
    st.write(
        f"In 2000, Edo State had roughly **{fmt_ha(forest_2000)}** of forest-like tree cover "
        "(canopy of 30% or more). Much of what remains sits in forest reserves and community forests."
    )

    st.header("2. Loss builds up year by year")
    st.write("Move the slider to watch cumulative loss accumulate across the 18 LGAs.")
    year = st.slider("Cumulative loss up to", YEAR_MIN, YEAR_MAX, YEAR_MAX, key="story_year")
    vals = lga_values(yearly[yearly.year <= year])
    st_folium(build_map(vals, f"Cumulative loss to {year} (ha)"), height=520, use_container_width=True,
              returned_objects=[])

    st.header("3. The pace has not been steady")
    fig = px.bar(by_year.reset_index(), x="year", y="loss_ha", labels={"loss_ha": "Loss (ha)", "year": ""})
    fig.update_traces(marker_color="#b2182b")
    fig.update_layout(margin=dict(l=0, r=0, t=10, b=0), height=320)
    st.plotly_chart(fig, use_container_width=True)
    st.write(f"Loss peaked in **{peak_year}**, with about **{fmt_ha(peak_val)}** cleared in that year alone.")

    st.header("4. Where to act first")
    st.write(
        f"**{top['lga']}** recorded the largest cumulative loss (**{fmt_ha(top['loss_total_ha'])}**). "
        "The five LGAs below account for most of the damage:"
    )
    top5 = summary.sort_values("loss_total_ha", ascending=False).head(5)
    fig2 = px.bar(top5.sort_values("loss_total_ha"), x="loss_total_ha", y="lga", orientation="h",
                  labels={"loss_total_ha": "Loss since 2000 (ha)", "lga": ""})
    fig2.update_traces(marker_color="#d6604d")
    fig2.update_layout(margin=dict(l=0, r=0, t=10, b=0), height=300)
    st.plotly_chart(fig2, use_container_width=True)

    if v2 is not None:
        st.header("4b. Where loss is speeding up")
        tr = {t["trend"]: t for t in v2["trend"]}
        pr = {t["priority"]: t for t in v2["priority"]}
        a, b, c = st.columns(3)
        a.metric("Significant hotspot cells (Gi*, FDR 5%)", f"{v2['gi_hot_fdr_cells']:,}")
        b.metric("Priority 1: hotspot and still growing", f"{pr.get(1, {}).get('cells', 0):,}",
                 f"{pr.get(1, {}).get('loss_recent_ha', 0):,.0f} ha lost 2018-25", delta_color="off")
        c.metric("Cells with new or intensifying loss", f"{tr['New']['cells'] + tr['Intensifying']['cells']:,}")
        if lga_trends is not None:
            t = lga_trends[(lga_trends.loss_2018_21_ha + lga_trends.loss_2022_25_ha) > 1000]
            fig_t = px.bar(t.sort_values("change_late_vs_early_pct"), x="change_late_vs_early_pct", y="lga",
                           orientation="h", labels={"change_late_vs_early_pct": "Loss 2022-25 vs 2018-21 (%)", "lga": ""},
                           color=t.sort_values("change_late_vs_early_pct")["change_late_vs_early_pct"] > 0,
                           color_discrete_map={True: "#c62828", False: "#5b8c5a"})
            fig_t.update_layout(showlegend=False, height=420, margin=dict(l=0, r=0, t=10, b=0))
            st.plotly_chart(fig_t, use_container_width=True)

    if pa_stats is not None and v2 is not None and "pa_share_of_recent_loss_pct" in v2:
        st.header("4c. Protected on paper")
        st.write(
            f"Forest reserves and protected areas cover **{v2['pa_share_of_edo_area_pct']:.0f}%** of Edo, but "
            f"**{v2['pa_share_of_recent_loss_pct']:.0f}%** of the tree cover lost in 2018-2025 was inside them "
            f"({v2['pa_loss_recent_ha']:,.0f} ha)."
        )
        show = pa_stats[pa_stats.forest2000_ha > 1000][["NAME", "DESIG_ENG", "forest2000_ha", "loss_recent_ha", "loss_pct"]]
        st.dataframe(show.rename(columns={"NAME": "Reserve", "DESIG_ENG": "Type", "forest2000_ha": "Forest 2000 (ha)",
                                          "loss_recent_ha": "Lost 2018-25 (ha)", "loss_pct": "Lost since 2000 (%)"})
                     .head(12).round(1), hide_index=True, use_container_width=True)
        st.caption("Some clearing in reserves may be inside licensed plantation concessions; check against Forestry Commission records.")

    st.header("5. Seeing it from space")
    before, after = ASSETS / "before.png", ASSETS / "after.png"
    if before.exists() and after.exists():
        if HAS_COMPARE:
            image_comparison(img1=str(before), img2=str(after), label1="Baseline", label2="Recent", width=900)
        else:
            a, b = st.columns(2)
            a.image(str(before), caption="Baseline")
            b.image(str(after), caption="Recent")
    else:
        st.info("Add `assets/before.png` and `assets/after.png` (QGIS exports of a forest-reserve hotspot, "
                "baseline vs recent) to show the before/after slider here.")

    st.header("6. Early detection")
    if "radd_alert_ha" in summary.columns:
        alerts = summary.sort_values("radd_alert_ha", ascending=False).head(5)
        st.write("Sentinel-1 radar alerts (RADD) flag new disturbance in primary forest within days to weeks. "
                 "LGAs with the most alerted area since 2018:")
        st.dataframe(alerts[["lga", "radd_alert_ha", "radd_confirmed_ha"]].round(1), hide_index=True,
                     use_container_width=True)
    else:
        st.info("RADD alert statistics were not included in this run.")

    st.header("7. Recommendations")
    st.markdown(
        f"- Prioritise patrols and community engagement in **{top['lga']}** and the other top-ranked LGAs.\n"
        "- Use weekly radar alerts to trigger field verification inside forest reserves.\n"
        "- Combine this map with road and settlement layers to identify access corridors driving clearing.\n"
        "- Validate hotspots on the ground before enforcement decisions."
    )
    st.caption("Switch to the Dashboard in the sidebar to explore the data yourself.")


# ------------------------------------------------------------------ DASHBOARD
else:
    st.title("ForestWatch Edo - Dashboard")

    with st.sidebar:
        st.markdown("### Filters")
        yr = st.slider("Years", YEAR_MIN, YEAR_MAX, (2018, YEAR_MAX))
        all_lgas = sorted(summary["lga"].unique())
        sel = st.multiselect("LGAs (empty = all)", all_lgas)
        metric = st.selectbox("Map metric", ["Loss in selected years (ha)", "Share of 2000 forest lost (%)"])
        show_grid = st.checkbox("Load hotspot grid layer", value=grid is not None, disabled=grid is None)
        grid_min = st.slider("Min. grid-cell loss (ha)", 0.0, 50.0, 5.0) if grid is not None else 0.0

    d = yearly[(yearly.year >= yr[0]) & (yearly.year <= yr[1])]
    if sel:
        d = d[d.lga.isin(sel)]
    s = summary[summary.lga.isin(sel)] if sel else summary

    loss_sel = d["loss_ha"].sum()
    forest_base = s["forest_2000_ha"].sum()
    by_lga = d.groupby("lga")["loss_ha"].sum().sort_values(ascending=False)
    by_year = d.groupby("year")["loss_ha"].sum()

    k1, k2, k3, k4 = st.columns(4)
    k1.metric(f"Loss {yr[0]}-{yr[1]}", fmt_ha(loss_sel))
    k2.metric("Share of 2000 forest", f"{100 * loss_sel / forest_base:.1f}%" if forest_base else "n/a")
    k3.metric("Hottest LGA", by_lga.index[0] if len(by_lga) and by_lga.iloc[0] > 0 else "n/a")
    k4.metric("Peak year", int(by_year.idxmax()) if len(by_year) and by_year.max() > 0 else "n/a")

    tab_map, tab_trend, tab_rank, tab_detect, tab_data = st.tabs(
        ["🗺️ Map", "📈 Trends", "🏆 Ranking", "📡 Detection", "📄 Data"]
    )

    with tab_map:
        if metric.startswith("Loss"):
            vals = lga_values(d)
            lab = "Loss (ha)"
        else:
            base = summary.set_index("lga")["forest_2000_ha"]
            vals = {k: (100 * v / base[k] if base.get(k, 0) else 0.0) for k, v in lga_values(d).items()}
            lab = "Share of 2000 forest lost (%)"
        st_folium(build_map(vals, lab, grid if show_grid else None, grid_min), height=560,
                  use_container_width=True, returned_objects=[])

    with tab_trend:
        top_lgas = list(by_lga.head(5).index)
        dd = d.assign(group=d["lga"].where(d["lga"].isin(top_lgas), "Other LGAs"))
        fig = px.bar(dd.groupby(["year", "group"], as_index=False)["loss_ha"].sum(), x="year", y="loss_ha",
                     color="group", labels={"loss_ha": "Loss (ha)", "year": "", "group": ""})
        fig.update_layout(height=380, margin=dict(l=0, r=0, t=10, b=0))
        st.plotly_chart(fig, use_container_width=True)

        cum = yearly[yearly.lga.isin(sel)] if sel else yearly
        cum = cum.groupby("year", as_index=False)["loss_ha"].sum()
        cum["cumulative_ha"] = cum["loss_ha"].cumsum()
        fig2 = px.area(cum, x="year", y="cumulative_ha", labels={"cumulative_ha": "Cumulative loss (ha)", "year": ""})
        fig2.update_layout(height=300, margin=dict(l=0, r=0, t=10, b=0))
        st.plotly_chart(fig2, use_container_width=True)

    with tab_rank:
        rank = by_lga.reset_index().rename(columns={"loss_ha": "loss_selected_ha"})
        fig = px.bar(rank.sort_values("loss_selected_ha"), x="loss_selected_ha", y="lga", orientation="h",
                     labels={"loss_selected_ha": "Loss in selected years (ha)", "lga": ""})
        fig.update_traces(marker_color="#d6604d")
        fig.update_layout(height=520, margin=dict(l=0, r=0, t=10, b=0))
        st.plotly_chart(fig, use_container_width=True)

    with tab_detect:
        cols = [c for c in ["s2_change_ha", "radd_alert_ha", "radd_confirmed_ha"] if c in summary.columns]
        if not cols:
            st.info("Sentinel-2 change and RADD statistics were not included in this run.")
        else:
            st.write("Recent change (Sentinel-2 baseline vs recent) and radar alerts (RADD) per LGA, in hectares.")
            det = s[["lga"] + cols].sort_values(cols[0], ascending=False)
            long = det.melt(id_vars="lga", var_name="source", value_name="ha")
            fig = px.bar(long, x="lga", y="ha", color="source", barmode="group", labels={"ha": "Area (ha)", "lga": ""})
            fig.update_layout(height=420, margin=dict(l=0, r=0, t=10, b=0))
            st.plotly_chart(fig, use_container_width=True)

    with tab_data:
        st.dataframe(s.round(1), hide_index=True, use_container_width=True)
        st.download_button("Download LGA summary (CSV)", s.to_csv(index=False).encode(), "edo_lga_summary.csv")
        st.download_button("Download loss by year (CSV)", d.to_csv(index=False).encode(), "edo_loss_by_year.csv")
