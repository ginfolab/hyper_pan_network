# =====================================================================================
# update_cys_fig6_regions.py  -  put the Figure 6 regions into the Figure 5 Cytoscape session
#
# The node table of the input session "Figure5_groups.cys" has the region columns of the layout step (columns Region,
# SubRegion, Region_color, SubRegion_color, Region_inherited_from_parent). This script writes a copy of the
# session in which, for every unit node:
#   SubRegion / Region          = the unit's subregion / region in Figure 6 (Unit_Region_Mapping_scheme2.txt;
#                                 empty for units that are not in Figure 6, i.e. units with fewer than 5 genes)
#   SubRegion_color             = the colour used in Figure 5C (white for units not in Figure 6)
#   Region_color                = one colour per Figure 6 region (white for units not in Figure 6)
#   Region_inherited_from_parent = false (Figure 6 assigns every unit its own region)
# and adds two visual styles that differ from the session's "default" style only in the node fill:
#   "Figure5B_COG"            fill = Function_color (COG category)
#   "Figure5C_Fig6_subregion" fill = SubRegion_color (Figure 6 subregion)
# Everything else in the session (layout, locked sizes/labels/edge widths, groups, other tables) is copied
# byte for byte. The original session file is not changed.
# Usage : python update_cys_fig6_regions.py <in.cys> <Unit_Region_Mapping_scheme2.txt> <out.cys>
# =====================================================================================
import sys, io, re, csv, zipfile
import pandas as pd

# purples = Region 1, oranges = Region 2, blues = Region 3, the region colours of Figures 6, S7, S8 and S9; light -> dark by subregion
SUBREGION_COL = {"Region_1.1": "#BCBBD8", "Region_1.2": "#8E8DBE", "Region_1.3": "#6C6A9F", "Region_1.4": "#54537C",
                 "Region_2.1": "#F0C393", "Region_2.2": "#E18727", "Region_2.3": "#9D5E1B",
                 "Region_3.1": "#80B9DA", "Region_3.2": "#0072B5", "Region_3.3": "#00507F"}
REGION_COL = {"Region_1": "#7876B1", "Region_2": "#E18727", "Region_3": "#0072B5"}
NEW_STYLES = {"Figure5B_COG": "Function_color", "Figure5C_Fig6_subregion": "SubRegion_color"}


def main(cys_in, region_map, cys_out):
    R = pd.read_csv(region_map, sep="\t")
    sub = dict(zip(R.Unit, R.SubRegion)); reg = dict(zip(R.Unit, R.Region))
    zin = zipfile.ZipFile(cys_in)
    names = zin.namelist()
    tab = [n for n in names if "SHARED_ATTRS-org.cytoscape.model.CyNode" in n]
    viz = [n for n in names if n.endswith("session_vizmap.xml")]
    assert len(tab) == 1 and len(viz) == 1, (tab, viz)

    # --- node table ------------------------------------------------------------------------------------------
    raw = zin.read(tab[0]).decode("utf-8")
    rows = list(csv.reader(io.StringIO(raw)))
    hdr = rows[1]; ix = {c: hdr.index(c) for c in hdr}
    n_unit = n_in = 0
    for r in rows[5:]:
        if len(r) != len(hdr) or not r[ix["shared name"]].startswith("S1_"):
            continue
        n_unit += 1
        u = re.sub(r"^S1_M", "Module_", r[ix["shared name"]])
        s = sub.get(u, ""); g = reg.get(u, "")
        n_in += s != ""
        r[ix["SubRegion"]], r[ix["Region"]] = s, g
        r[ix["SubRegion_color"]] = SUBREGION_COL.get(s, "#FFFFFF")
        r[ix["Region_color"]] = REGION_COL.get(g, "#FFFFFF")
        r[ix["Region_inherited_from_parent"]] = "false"
    buf = io.StringIO()
    csv.writer(buf, quoting=csv.QUOTE_ALL, lineterminator="\r\n").writerows(rows)
    new_tab = buf.getvalue()
    if raw.endswith("\r\n") is False:              # keep the original file's last-line ending
        new_tab = new_tab[:-2]

    # --- visual styles ---------------------------------------------------------------------------------------
    vz = zin.read(viz[0]).decode("utf-8")
    i = vz.find('<visualStyle name="default">'); j = vz.find("</visualStyle>", i) + len("</visualStyle>")
    assert i >= 0, "no default style"
    base = vz[i:j]
    add = ""
    for name, attr in NEW_STYLES.items():
        assert f'<visualStyle name="{name}">' not in vz, f"style {name} already in the session"
        st = base.replace('<visualStyle name="default">', f'<visualStyle name="{name}">', 1)
        st, k = re.subn(r'(<visualProperty default="[^"]*" name="NODE_FILL_COLOR">\s*<passthroughMapping attributeName=")'
                        r'Module_color_hex(")', r"\g<1>" + attr + r"\g<2>", st)
        assert k == 1, f"fill mapping not found for {name}"
        add += "\n    " + st
    new_vz = vz[:j] + add + vz[j:]

    # --- write the copy: same entries, same order, same compression -------------------------------------------
    with zipfile.ZipFile(cys_out, "w") as zout:
        for info in zin.infolist():
            data = zin.read(info.filename)
            if info.filename == tab[0]:
                data = new_tab.encode("utf-8")
            elif info.filename == viz[0]:
                data = new_vz.encode("utf-8")
            zout.writestr(info, data, compress_type=info.compress_type)
    print(f"units {n_unit}; with a Figure 6 subregion {n_in}; styles added: {', '.join(NEW_STYLES)}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit("usage: python update_cys_fig6_regions.py <in.cys> <Unit_Region_Mapping_scheme2.txt> <out.cys>")
    main(*sys.argv[1:4])
