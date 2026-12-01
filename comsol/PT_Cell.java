/*
 * PT_Cell.java  -  ptpipe COMSOL template, level L2/L3 for metasurfaces (3D periodic unit cell, nm)
 *
 * Rectangular unit cell px x py with Floquet periodic conditions on both lateral pairs of faces, periodic
 * ports on top (excited, normal incidence) and bottom, a substrate, optional uniform films on it and
 * resonators ("inclusions": disks, spheres, boxes) on top of the films, surrounded by the superstrate.
 * The periodic faces are meshed by copying the mesh of the opposite face, so that the Floquet condition
 * maps identical nodes.
 *
 * Optics, per wavelength: R = |S11|^2 and T = |S21|^2 (zeroth order), absorption from the dissipated power
 * int(Qh)/P_in in the inclusions and in every film (independent of R and T: 1 - R - T - A is a check).
 * The ports carry only the zeroth order: the cell must be sub-diffractive, max(px, py) < lam_min/max(n_sup, n_sub)
 * (refused by `python -m ptpipe.case check`).
 *
 * Heat, at lam_heat: the same study continues with a stationary heat-transfer step (it inherits the full EM
 * solution, see AGENTS.md); periodic lateral conditions, adiabatic top, T = T0 at the bottom of the substrate
 * slab of thickness h_sub. Exact check: below the sources the laterally averaged temperature is the 1D
 * solution, <dT>(z = 0) = A I h_sub / k_sub, for any pattern. The pattern adds a local excess
 * dT_max - <dT>(0), which is the quantity a device-level model (PT_Device, with A from this cell) cannot see.
 *
 * Configuration: comsol/cell.cfg
 *   px, py (nm); n_sup, n_sub; layers = 1.45:20, ... (films top -> bottom, optional; material:thickness_nm)
 *   inclusions = cells/<file>.txt  (lines: disk x y z R h | sphere x y z R | box x y z lx ly lz ;
 *                                   x, y in the cell [0, px] x [0, py]; z = centre height above the films, nm)
 *   material (inclusions, default Au), lams, lam_heat, pol (x | y), I_phys_Wcm2,
 *   k_sup, k_sub, k_incl (W/m/K), h_incl (mesh size in the inclusions, nm), el_per_lambda
 * Output: results/<tag>_RTA.txt, results/<tag>_thermal.txt, results/<tag>_log.txt
 */

import com.comsol.model.*;
import com.comsol.model.util.*;
import java.io.*;
import java.util.*;

public class PT_Cell {

  static String BASE = "/path/to/ptpipe/";   // set automatically by run_validation.sh

  public static Model run() {
    try { return runImpl(); } catch (Exception e) { throw new RuntimeException(e); }
  }

  static Model runImpl() throws Exception {
    try { String r = System.getProperty("ptpipe.root"); if (r != null) BASE = r.endsWith("/") ? r : r + "/"; } catch (Exception e) { }
    Map<String, String> cfg = readCfg(BASE + "comsol/cell.cfg");
    String tag = g(cfg, "tag", "cell");
    PrintWriter log = new PrintWriter(new FileWriter(BASE + "results/" + tag + "_log.txt"), true);
    log.println("cfg: " + cfg);
    double[] lams = list(g(cfg, "lams", "450:10:900"));
    double lamHeat = Double.parseDouble(g(cfg, "lam_heat", "532"));
    double lamMin = Math.min(Arrays.stream(lams).min().getAsDouble(), lamHeat);
    double lamMax = Math.max(Arrays.stream(lams).max().getAsDouble(), lamHeat);
    String pol = g(cfg, "pol", "x");
    double px = Double.parseDouble(g(cfg, "px", "300")), py = Double.parseDouble(g(cfg, "py", g(cfg, "px", "300")));
    double nSup = Double.parseDouble(g(cfg, "n_sup", "1.0")), nSub = Double.parseDouble(g(cfg, "n_sub", "1.52"));
    if (Math.max(px, py) * Math.max(nSup, nSub) >= lamMin)
      log.println("WARN the cell is not sub-diffractive at " + lamMin + " nm: higher orders propagate and the zeroth-order ports reflect them");

    // films top -> bottom (optional)
    List<String> fm = new ArrayList<>(); List<Double> fd = new ArrayList<>();
    String ls = g(cfg, "layers", "").trim();
    if (!ls.isEmpty() && !ls.equalsIgnoreCase("none")) for (String t : ls.split(",")) {
      t = t.trim(); int c = t.lastIndexOf(':'); fm.add(t.substring(0, c).trim()); fd.add(Double.parseDouble(t.substring(c + 1).trim()));
    }
    int NL = fm.size(); double D = 0; for (double x : fd) D += x;

    // inclusions
    List<String[]> inc = new ArrayList<>();
    double zTop = 0;
    BufferedReader br = new BufferedReader(new FileReader(BASE + "comsol/" + g(cfg, "inclusions", "cells/none.txt")));
    String s;
    while ((s = br.readLine()) != null) {
      s = s.trim(); if (s.isEmpty() || s.startsWith("#") || s.startsWith("%")) continue;
      String[] t = s.split("[\\s,]+"); inc.add(t);
      double z = Double.parseDouble(t[3]);
      double hz = t[0].equals("disk") ? Double.parseDouble(t[5]) / 2 : t[0].equals("sphere") ? Double.parseDouble(t[4]) : Double.parseDouble(t[6]) / 2;
      zTop = Math.max(zTop, z + hz);
      double x = Double.parseDouble(t[1]), y = Double.parseDouble(t[2]);
      double rx = t[0].equals("box") ? Double.parseDouble(t[4]) / 2 : Double.parseDouble(t[4]);
      double ry = t[0].equals("box") ? Double.parseDouble(t[5]) / 2 : rx;
      if (x - rx < 0 || x + rx > px || y - ry < 0 || y + ry > py) log.println("WARN inclusion crosses the cell boundary: " + s);
      if (z - hz < -1e-9) log.println("WARN inclusion below the top of the films: " + s);
    }
    br.close();
    int NI = inc.size();
    log.printf(Locale.US, "cell %.1f x %.1f nm, %d films (%.1f nm), %d inclusions, top of the inclusions %.1f nm above the films%n", px, py, NL, D, NI, zTop);

    Model model = ModelUtil.create("Model");
    model.modelPath(BASE + "comsol");
    model.label("PT_Cell_" + tag + ".mph");
    model.param().set("lam0", lamHeat + "[nm]");
    model.param().set("lam_nm", "lam0/1[nm]");
    model.param().set("lam_min", lamMin + "[nm]");
    model.param().set("lam_max", lamMax + "[nm]");
    model.param().set("px", px + "[nm]"); model.param().set("py", py + "[nm]");
    model.param().set("n_sup", nSup + ""); model.param().set("n_sub", nSub + "");
    model.param().set("D_films", D + "[nm]");
    model.param().set("h_sup", (zTop + 0.6 * lamMax / nSup) + "[nm]", "Superstrate above the films");
    model.param().set("h_sub", g(cfg, "h_sub", String.valueOf(0.6 * lamMax / nSub)) + "[nm]", "Substrate slab (T = T0 at its bottom)");
    model.param().set("P_in", "1[W]", "Port input power per cell");
    model.param().set("I_inc", "P_in/(px*py)", "Incident intensity of the computation");
    model.param().set("I_phys", g(cfg, "I_phys_Wcm2", "1e3") + "[W/cm^2]", "Intensity used in the thermal problem");
    model.param().set("k_sup", g(cfg, "k_sup", "0.026") + "[W/(m*K)]");
    model.param().set("k_sub", g(cfg, "k_sub", "1.38") + "[W/(m*K)]");
    model.param().set("k_incl", g(cfg, "k_incl", "314") + "[W/(m*K)]");
    model.param().set("k_film", g(cfg, "k_film", "1.38") + "[W/(m*K)]");
    model.param().set("T0", "293.15[K]");
    double hsup = zTop + 0.6 * lamMax / nSup, hsub = model.param().evaluate("h_sub") * 1e9;

    // ------------------------------------------------------------------ geometry (z = 0: top of the substrate)
    model.component().create("comp1", true);
    model.component("comp1").geom().create("geom1", 3);
    model.component("comp1").geom("geom1").lengthUnit("nm");
    block(model, "b_sub", -hsub, hsub);
    double z = D; double[] z0 = new double[NL], z1 = new double[NL];
    for (int k = 0; k < NL; k++) { z1[k] = z; z0[k] = z - fd.get(k); z = z0[k]; block(model, "b_L" + k, z0[k], fd.get(k)); }
    block(model, "b_sup", D, hsup);
    for (int q = 0; q < NI; q++) {
      String[] t = inc.get(q); double x = Double.parseDouble(t[1]), y = Double.parseDouble(t[2]), zc = D + Double.parseDouble(t[3]);
      String f = "inc" + q;
      if (t[0].equals("disk")) {
        model.component("comp1").geom("geom1").create(f, "Cylinder");
        model.component("comp1").geom("geom1").feature(f).set("r", t[4]);
        model.component("comp1").geom("geom1").feature(f).set("h", t[5]);
        model.component("comp1").geom("geom1").feature(f).set("pos", new String[]{x + "", y + "", (zc - Double.parseDouble(t[5]) / 2) + ""});
      } else if (t[0].equals("sphere")) {
        model.component("comp1").geom("geom1").create(f, "Sphere");
        model.component("comp1").geom("geom1").feature(f).set("r", t[4]);
        model.component("comp1").geom("geom1").feature(f).set("pos", new String[]{x + "", y + "", zc + ""});
      } else {
        model.component("comp1").geom("geom1").create(f, "Block");
        model.component("comp1").geom("geom1").feature(f).set("size", new String[]{t[4], t[5], t[6]});
        model.component("comp1").geom("geom1").feature(f).set("base", "center");
        model.component("comp1").geom("geom1").feature(f).set("pos", new String[]{x + "", y + "", zc + ""});
      }
    }
    model.component("comp1").geom("geom1").run("fin");
    log.println("Domains: " + model.component("comp1").geom("geom1").getNDomains());

    // ------------------------------------------------------------------ selections
    double e = 1e-3;
    box(model, "s_sub", 3, -e, px + e, -e, py + e, -hsub - e, e);
    String[] Lsel = new String[NL];
    for (int k = 0; k < NL; k++) { box(model, "sL" + k, 3, -e, px + e, -e, py + e, z0[k] - e, z1[k] + e); Lsel[k] = "sL" + k; }
    String[] Isel = new String[NI];
    for (int q = 0; q < NI; q++) {
      String[] t = inc.get(q); double x = Double.parseDouble(t[1]), y = Double.parseDouble(t[2]), zc = D + Double.parseDouble(t[3]);
      double rb = t[0].equals("disk") ? Math.sqrt(Math.pow(Double.parseDouble(t[4]), 2) + Math.pow(Double.parseDouble(t[5]) / 2, 2))
                : t[0].equals("sphere") ? Double.parseDouble(t[4])
                : 0.5 * Math.sqrt(Math.pow(Double.parseDouble(t[4]), 2) + Math.pow(Double.parseDouble(t[5]), 2) + Math.pow(Double.parseDouble(t[6]), 2));
      ball(model, "sI" + q, x, y, zc, rb * 1.01); Isel[q] = "sI" + q;
    }
    union(model, "s_incl", 3, NI > 0 ? Isel : new String[]{});
    box(model, "s_supbox", 3, -e, px + e, -e, py + e, D - e, D + hsup + e);
    model.component("comp1").selection().create("s_sup", "Difference");
    model.component("comp1").selection("s_sup").set("entitydim", 3);
    model.component("comp1").selection("s_sup").set("add", new String[]{"s_supbox"});
    model.component("comp1").selection("s_sup").set("subtract", new String[]{"s_incl"});
    union(model, "s_films", 3, Lsel);
    box(model, "f_top", 2, -e, px + e, -e, py + e, D + hsup - e, D + hsup + e);
    box(model, "f_bot", 2, -e, px + e, -e, py + e, -hsub - e, -hsub + e);
    box(model, "f_x0", 2, -e, e, -e, py + e, -hsub - e, D + hsup + e);
    box(model, "f_x1", 2, px - e, px + e, -e, py + e, -hsub - e, D + hsup + e);
    box(model, "f_y0", 2, -e, px + e, -e, e, -hsub - e, D + hsup + e);
    box(model, "f_y1", 2, -e, px + e, py - e, py + e, -hsub - e, D + hsup + e);
    union(model, "f_x", 2, new String[]{"f_x0", "f_x1"});
    union(model, "f_y", 2, new String[]{"f_y0", "f_y1"});
    box(model, "f_z0", 2, -e, px + e, -e, py + e, -e, e);   // plane z = 0 (top of the substrate), for <T>
    try {
      for (String q : new String[]{"s_sub", "s_sup", "s_incl", "s_films"}) log.println("Selection " + q + ": " + Arrays.toString(model.component("comp1").selection(q).entities(3)));
      for (String q : new String[]{"f_top", "f_bot", "f_x0", "f_x1", "f_y0", "f_y1", "f_z0"}) log.println("Selection " + q + ": " + Arrays.toString(model.component("comp1").selection(q).entities(2)));
    } catch (Exception ex) { log.println("WARN diag: " + ex.getMessage()); }

    // ------------------------------------------------------------------ materials
    material(model, "m_sup", "s_sup", "n_sup^2", "k_sup");
    material(model, "m_sub", "s_sub", "n_sub^2", "k_sub");
    double[] nkL = new double[NL], kL = new double[NL]; String[] epsL = new String[NL];
    for (int k = 0; k < NL; k++) {
      String ee = epsExpr(model, fm.get(k), lamMin, lamMax, log); nkL[k] = lastNK[0]; kL[k] = lastNK[1]; epsL[k] = ee;
      material(model, "m_L" + k, "sL" + k, ee, "k_film");
      model.component("comp1").material("m_L" + k).label("Film " + k + ": " + fm.get(k) + " " + fd.get(k) + " nm");
    }
    String matSpec = g(cfg, "material", "Au");
    String epsI = epsExpr(model, matSpec, lamMin, lamMax, log);
    double kI = lastNK[1];
    if (NI > 0) material(model, "m_incl", "s_incl", epsI, "k_incl");

    // ------------------------------------------------------------------ variables and operators
    model.component("comp1").variable().create("var1");
    model.component("comp1").variable("var1").set("Rcell", "abs(emw.S11)^2", "Reflectance (zeroth order)");
    model.component("comp1").variable("var1").set("Tcell", "abs(emw.S21)^2", "Transmittance (zeroth order)");
    intop(model, "i_incl", "s_incl");
    model.component("comp1").variable("var1").set("A_incl", NI > 0 ? "i_incl(emw.Qh)/P_in" : "0", "Absorption in the inclusions");
    StringBuilder aq = new StringBuilder(NI > 0 ? "A_incl" : "0");
    for (int k = 0; k < NL; k++) {
      intop(model, "iL" + k, "sL" + k);
      model.component("comp1").variable("var1").set("A_L" + k, "iL" + k + "(emw.Qh)/P_in", "Absorption in film " + k);
      aq.append(" + A_L").append(k);
    }
    model.component("comp1").variable("var1").set("A_Q", aq.toString(), "Total absorption from Qh");
    model.component("comp1").cpl().create("avz0", "Average");
    model.component("comp1").cpl("avz0").set("opname", "avz0");
    model.component("comp1").cpl("avz0").selection().geom("geom1", 2);
    model.component("comp1").cpl("avz0").selection().named("f_z0");
    model.component("comp1").cpl().create("maxI", "Maximum");
    model.component("comp1").cpl("maxI").set("opname", "maxI");
    model.component("comp1").cpl("maxI").selection().named(NI > 0 ? "s_incl" : "s_sup");
    model.component("comp1").cpl().create("maxAll", "Maximum");
    model.component("comp1").cpl("maxAll").set("opname", "maxAll");
    model.component("comp1").cpl("maxAll").selection().all();

    // ------------------------------------------------------------------ EM physics
    model.component("comp1").physics().create("ewfd", "ElectromagneticWaves", "geom1");
    model.component("comp1").physics("ewfd").create("port1", "Port", 2);
    model.component("comp1").physics("ewfd").feature("port1").selection().named("f_top");
    model.component("comp1").physics("ewfd").create("port2", "Port", 2);
    model.component("comp1").physics("ewfd").feature("port2").selection().named("f_bot");
    String[] E0 = pol.equals("y") ? new String[]{"0", "1", "0"} : new String[]{"1", "0", "0"};
    for (String pt : new String[]{"port1", "port2"}) {
      try { model.component("comp1").physics("ewfd").feature(pt).set("PortType", "Periodic"); } catch (Exception ex) { log.println("WARN PortType " + pt + ": " + ex.getMessage()); }
      try { model.component("comp1").physics("ewfd").feature(pt).set("Polarization", "UserDefined"); } catch (Exception ex) { }
      try { model.component("comp1").physics("ewfd").feature(pt).set("Eampl", E0); } catch (Exception ex) { log.println("WARN Eampl " + pt + ": " + ex.getMessage()); }
      try { model.component("comp1").physics("ewfd").feature(pt).set("E0", E0); } catch (Exception ex) { }
      for (String a : new String[]{"alpha1_inc", "alpha2_inc", "alpha_inc"}) { try { model.component("comp1").physics("ewfd").feature(pt).set(a, "0"); } catch (Exception ex) { } }
    }
    try { model.component("comp1").physics("ewfd").feature("port1").set("PortExcitation", "on"); } catch (Exception ex) { log.println("WARN PortExcitation: " + ex.getMessage()); }
    try { model.component("comp1").physics("ewfd").feature("port1").set("Pin", "P_in"); } catch (Exception ex) { log.println("WARN Pin: " + ex.getMessage()); }
    for (String pt : new String[]{"port1", "port2"}) {
      try {
        for (String q : model.component("comp1").physics("ewfd").feature(pt).properties()) {
          String v; try { v = model.component("comp1").physics("ewfd").feature(pt).getString(q); } catch (Exception ex) { v = "(array)"; }
          log.println(pt + " property " + q + " = " + v);
        }
      } catch (Exception ex) { log.println("WARN port dump: " + ex.getMessage()); }
    }
    for (String[] pc : new String[][]{{"pcx", "f_x"}, {"pcy", "f_y"}}) {
      model.component("comp1").physics("ewfd").create(pc[0], "PeriodicCondition", 2);
      model.component("comp1").physics("ewfd").feature(pc[0]).selection().named(pc[1]);
      try { model.component("comp1").physics("ewfd").feature(pc[0]).set("PeriodicType", "Floquet"); } catch (Exception ex) { log.println("WARN PeriodicType: " + ex.getMessage()); }
      try { model.component("comp1").physics("ewfd").feature(pc[0]).set("Floquet_source", "FromPeriodicPort"); } catch (Exception ex) { log.println("WARN Floquet_source: " + ex.getMessage()); }
    }

    // ------------------------------------------------------------------ heat transfer
    model.component("comp1").physics().create("ht", "HeatTransfer", "geom1");
    model.component("comp1").physics("ht").feature("init1").set("Tinit", "T0");
    // heat source = explicit loss density 0.5 w eps0 Im(eps)|E|^2 (emw.Qh is not defined in the stationary step),
    // scaled to I_phys, in the inclusions and in the lossy films
    List<String[]> src = new ArrayList<>();
    if (NI > 0) src.add(new String[]{"s_incl", epsI});
    for (int k = 0; k < NL; k++) if (kL[k] > 1e-6 || fm.get(k).startsWith("nk:") || fm.get(k).equalsIgnoreCase("Au")) src.add(new String[]{"sL" + k, epsL[k]});
    for (int q = 0; q < src.size(); q++) {
      String vg = "var_q" + q;
      model.component("comp1").variable().create(vg);
      model.component("comp1").variable(vg).selection().geom("geom1", 3);
      model.component("comp1").variable(vg).selection().named(src.get(q)[0]);
      model.component("comp1").variable(vg).set("Qx", "0.5*(2*pi*c_const/lam0)*epsilon0_const*" + imagEps(src.get(q)[1]) + "*(abs(emw.Ex)^2 + abs(emw.Ey)^2 + abs(emw.Ez)^2)");
      model.component("comp1").physics("ht").create("hs" + q, "HeatSource", 3);
      model.component("comp1").physics("ht").feature("hs" + q).selection().named(src.get(q)[0]);
      model.component("comp1").physics("ht").feature("hs" + q).set("Q0", "Qx*I_phys/I_inc");
    }
    model.component("comp1").physics("ht").create("temp1", "TemperatureBoundary", 2);
    model.component("comp1").physics("ht").feature("temp1").selection().named("f_bot");
    model.component("comp1").physics("ht").feature("temp1").set("T0", "T0");
    for (String[] pc : new String[][]{{"phx", "f_x"}, {"phy", "f_y"}}) {
      try {
        model.component("comp1").physics("ht").create(pc[0], "PeriodicHeat", 2);
        model.component("comp1").physics("ht").feature(pc[0]).selection().named(pc[1]);
      } catch (Exception ex) { log.println("WARN periodic heat " + pc[0] + ": " + ex.getMessage() + " (lateral faces left adiabatic: same result by symmetry for symmetric patterns)"); }
    }

    // ------------------------------------------------------------------ mesh: copy the periodic faces
    double hEm = lamMin / Math.max(nSup, nSub) / Double.parseDouble(g(cfg, "el_per_lambda", "8"));
    double hI = Double.parseDouble(g(cfg, "h_incl", "5"));
    model.component("comp1").mesh().create("mesh1");
    model.component("comp1").mesh("mesh1").feature("size").set("custom", "on");
    model.component("comp1").mesh("mesh1").feature("size").set("hmax", hEm + "");
    model.component("comp1").mesh("mesh1").feature("size").set("hmin", (hI / 4) + "");
    model.component("comp1").mesh("mesh1").feature("size").set("hgrad", g(cfg, "hgrad", "1.4"));
    model.component("comp1").mesh("mesh1").create("ftri_x", "FreeTri");
    model.component("comp1").mesh("mesh1").feature("ftri_x").selection().named("f_x0");
    model.component("comp1").mesh("mesh1").create("cpf_x", "CopyFace");
    model.component("comp1").mesh("mesh1").feature("cpf_x").selection("source").named("f_x0");
    model.component("comp1").mesh("mesh1").feature("cpf_x").selection("destination").named("f_x1");
    model.component("comp1").mesh("mesh1").create("ftri_y", "FreeTri");
    model.component("comp1").mesh("mesh1").feature("ftri_y").selection().named("f_y0");
    model.component("comp1").mesh("mesh1").create("cpf_y", "CopyFace");
    model.component("comp1").mesh("mesh1").feature("cpf_y").selection("source").named("f_y0");
    model.component("comp1").mesh("mesh1").feature("cpf_y").selection("destination").named("f_y1");
    model.component("comp1").mesh("mesh1").create("ftet1", "FreeTet");
    if (NI > 0) {
      model.component("comp1").mesh("mesh1").feature("ftet1").create("szI", "Size");
      model.component("comp1").mesh("mesh1").feature("ftet1").feature("szI").selection().geom("geom1", 3);
      model.component("comp1").mesh("mesh1").feature("ftet1").feature("szI").selection().named("s_incl");
      model.component("comp1").mesh("mesh1").feature("ftet1").feature("szI").set("custom", "on");
      model.component("comp1").mesh("mesh1").feature("ftet1").feature("szI").set("hmaxactive", true);
      model.component("comp1").mesh("mesh1").feature("ftet1").feature("szI").set("hmax", hI + "");
    }
    for (int k = 0; k < NL; k++) {   // lossy films: resolve the skin depth across the thickness
      double h = kL[k] > 0.5 ? Math.min(fd.get(k) / 3, lamMin / (4 * Math.PI * kL[k]) / 4) : Math.min(fd.get(k) / 2, hEm);
      model.component("comp1").mesh("mesh1").feature("ftet1").create("szL" + k, "Size");
      model.component("comp1").mesh("mesh1").feature("ftet1").feature("szL" + k).selection().geom("geom1", 3);
      model.component("comp1").mesh("mesh1").feature("ftet1").feature("szL" + k).selection().named("sL" + k);
      model.component("comp1").mesh("mesh1").feature("ftet1").feature("szL" + k).set("custom", "on");
      model.component("comp1").mesh("mesh1").feature("ftet1").feature("szL" + k).set("hmaxactive", true);
      model.component("comp1").mesh("mesh1").feature("ftet1").feature("szL" + k).set("hmax", h + "");
    }
    model.component("comp1").mesh("mesh1").run();
    try { log.println("Mesh elements: " + model.component("comp1").mesh("mesh1").getNumElem()); } catch (Exception ex) { }

    // ------------------------------------------------------------------ spectra
    model.study().create("std1");
    model.study("std1").create("freq", "Frequency");
    model.study("std1").feature("freq").set("plist", "c_const/lam0");
    model.study("std1").feature("freq").setEntry("activate", "ht", false);
    model.sol().create("sol1"); model.sol("sol1").study("std1"); model.sol("sol1").attach("std1"); model.sol("sol1").createAutoSequence("std1");
    model.result().dataset().create("dset_em", "Solution");
    model.result().dataset("dset_em").set("solution", "sol1");
    model.result().numerical().create("gev", "EvalGlobal");
    model.result().numerical("gev").set("data", "dset_em");
    String[] ex = new String[4 + NL]; String[] un = new String[4 + NL];
    ex[0] = "Rcell"; ex[1] = "Tcell"; ex[2] = "A_Q"; ex[3] = "A_incl";
    for (int k = 0; k < NL; k++) ex[4 + k] = "A_L" + k;
    Arrays.fill(un, "1");
    PrintWriter out = new PrintWriter(new FileWriter(BASE + "results/" + tag + "_RTA.txt"));
    StringBuilder hd = new StringBuilder("% lambda_nm R T A_Q 1-R-T A_incl");
    for (int k = 0; k < NL; k++) hd.append(" A_L").append(k);
    out.println(hd);
    for (double L : lams) {
      model.param().set("lam0", L + "[nm]");
      long t0 = System.currentTimeMillis();
      model.sol("sol1").runAll();
      double[] v = evalSafe(model, "gev", ex, un, log);
      StringBuilder sb = new StringBuilder(String.format(Locale.US, "%8.2f %12.6e %12.6e %12.6e %12.6e %12.6e", L, v[0], v[1], v[2], 1 - v[0] - v[1], v[3]));
      for (int k = 0; k < NL; k++) sb.append(String.format(Locale.US, " %12.6e", v[4 + k]));
      out.println(sb); out.flush();
      log.printf(Locale.US, "lam %.1f: R %.5f T %.5f A_Q %.5f 1-R-T %.5f (%.0f s)%n", L, v[0], v[1], v[2], 1 - v[0] - v[1], (System.currentTimeMillis() - t0) / 1e3);
    }
    out.close();

    // ------------------------------------------------------------------ heat at lam_heat (EM -> stationary heat in ONE study)
    model.param().set("lam0", lamHeat + "[nm]");
    model.sol("sol1").runAll();
    double Aheat = evalSafe(model, "gev", new String[]{"A_Q"}, new String[]{"1"}, log)[0];
    model.study().create("std2");
    model.study("std2").create("freq", "Frequency");
    model.study("std2").feature("freq").set("plist", "c_const/lam0");
    model.study("std2").feature("freq").setEntry("activate", "ht", false);
    model.study("std2").create("stat", "Stationary");
    model.study("std2").feature("stat").setEntry("activate", "ewfd", false);
    model.sol().create("sol2"); model.sol("sol2").study("std2"); model.sol("sol2").attach("std2"); model.sol("sol2").createAutoSequence("std2");
    model.sol("sol2").runAll();
    model.result().dataset().create("dset_ht", "Solution");
    model.result().dataset("dset_ht").set("solution", "sol2");
    model.result().numerical("gev").set("data", "dset_ht");
    double[] th = evalSafe(model, "gev", new String[]{"0", "avz0(T)-T0", "maxI(T)-T0", "maxAll(T)-T0"},
                          new String[]{"1", "K", "K", "K"}, log);
    th[0] = Aheat;
    double Iph = model.param().evaluate("I_phys"), ks = model.param().evaluate("k_sub");
    double ref = th[0] * Iph * hsub * 1e-9 / ks;
    log.printf(Locale.US, "check: <dT>(z=0) = %.6e K, 1D exact A I h_sub/k_sub = %.6e K (ratio %.5f)%n", th[1], ref, th[1] / ref);
    PrintWriter tf = new PrintWriter(new FileWriter(BASE + "results/" + tag + "_thermal.txt"));
    tf.println("% lambda_nm I_phys_Wcm2 A dT_mean_z0_K dT_1D_exact_K dT_max_incl_K dT_max_K h_sub_nm k_sub");
    tf.printf(Locale.US, "%8.2f %12.4e %12.6e %14.6e %14.6e %14.6e %14.6e %10.2f %8.4f%n", lamHeat, Iph / 1e4, th[0], th[1], ref, th[2], th[3], hsub, ks);
    tf.close();
    log.println("END");
    log.close();
    return model;
  }

  // ---------------------------------------------------------------- helpers
  static void block(Model m, String tag, double z0, double h) {
    m.component("comp1").geom("geom1").create(tag, "Block");
    m.component("comp1").geom("geom1").feature(tag).set("size", new String[]{"px", "py", h + ""});
    m.component("comp1").geom("geom1").feature(tag).set("pos", new String[]{"0", "0", z0 + ""});
  }
  static void box(Model m, String tag, int dim, double x0, double x1, double y0, double y1, double z0, double z1) {
    m.component("comp1").selection().create(tag, "Box");
    m.component("comp1").selection(tag).set("entitydim", dim);
    m.component("comp1").selection(tag).set("xmin", x0 + ""); m.component("comp1").selection(tag).set("xmax", x1 + "");
    m.component("comp1").selection(tag).set("ymin", y0 + ""); m.component("comp1").selection(tag).set("ymax", y1 + "");
    m.component("comp1").selection(tag).set("zmin", z0 + ""); m.component("comp1").selection(tag).set("zmax", z1 + "");
    m.component("comp1").selection(tag).set("condition", "inside");
  }
  static void ball(Model m, String tag, double x, double y, double z, double r) {
    m.component("comp1").selection().create(tag, "Ball");
    m.component("comp1").selection(tag).set("entitydim", 3);
    m.component("comp1").selection(tag).set("posx", x + ""); m.component("comp1").selection(tag).set("posy", y + "");
    m.component("comp1").selection(tag).set("posz", z + ""); m.component("comp1").selection(tag).set("r", r + "");
    m.component("comp1").selection(tag).set("condition", "inside");
  }
  static void union(Model m, String tag, int dim, String[] in) {
    m.component("comp1").selection().create(tag, "Union");
    m.component("comp1").selection(tag).set("entitydim", dim);
    m.component("comp1").selection(tag).set("input", in);
  }
  static void material(Model m, String tag, String sel, String eps, String k) {
    m.component("comp1").material().create(tag, "Common");
    m.component("comp1").material(tag).selection().named(sel);
    String[][] pr = {{"relpermittivity", eps}, {"relpermeability", "1"}, {"electricconductivity", "0"}, {"thermalconductivity", k}};
    for (String[] p : pr) m.component("comp1").material(tag).propertyGroup("def").set(p[0], new String[]{p[1], "0", "0", "0", p[1], "0", "0", "0", p[1]});
    m.component("comp1").material(tag).propertyGroup("def").set("density", "1000");
    m.component("comp1").material(tag).propertyGroup("def").set("heatcapacity", "1000");
  }
  static void intop(Model m, String tag, String sel) {
    m.component("comp1").cpl().create(tag, "Integration");
    m.component("comp1").cpl(tag).set("opname", tag);
    m.component("comp1").cpl(tag).selection().named(sel);
  }
  static Map<String, String> readCfg(String f) throws IOException {
    Map<String, String> c = new LinkedHashMap<>();
    BufferedReader br = new BufferedReader(new FileReader(f));
    String s;
    while ((s = br.readLine()) != null) {
      int h = s.indexOf('#'); if (h >= 0) s = s.substring(0, h);
      int e = s.indexOf('='); if (e < 0) continue;
      c.put(s.substring(0, e).trim(), s.substring(e + 1).trim());
    }
    br.close();
    return c;
  }
  static String g(Map<String, String> c, String k, String d) { return c.containsKey(k) ? c.get(k) : d; }
  static double[] list(String s) {
    s = s.trim();
    if (s.contains(":")) {
      String[] p = s.split(":");
      double a = Double.parseDouble(p[0]), st = Double.parseDouble(p[1]), b = Double.parseDouble(p[2]);
      int n = (int) Math.floor((b - a) / st + 1e-9) + 1;
      double[] o = new double[n]; for (int i = 0; i < n; i++) o[i] = a + i * st; return o;
    }
    String[] p = s.split(",");
    double[] o = new double[p.length]; for (int i = 0; i < p.length; i++) o[i] = Double.parseDouble(p[i].trim()); return o;
  }
  static double[] evalSafe(Model m, String gev, String[] ex, String[] un, PrintWriter log) {
    double[] out = new double[ex.length];
    for (int k = 0; k < ex.length; k++) {
      try {
        m.result().numerical(gev).set("expr", new String[]{ex[k]});
        m.result().numerical(gev).set("unit", new String[]{un[k]});
        out[k] = m.result().numerical(gev).getReal()[0][0];
      } catch (Exception e) { out[k] = Double.NaN; log.println("WARN eval " + ex[k] + ": " + e.getMessage()); }
    }
    return out;
  }
  // ---------------------------------------------------------------- materials (shared by the templates)
  // spec: "Au" (analytic, Etchegoin 2006) | "nk:<file relative to the repository>" (lambda_nm n k) | a real index "1.45"
  static int nkCount = 0;
  static boolean auDone = false;
  static double[] lastNK = {0, 0};
  static String epsExpr(Model model, String spec, double lamMin, double lamMax, PrintWriter log) throws IOException {
    spec = spec.trim();
    if (spec.equalsIgnoreCase("Au")) {
      if (!auDone) {
        String et = "(1.53 - 1/(145^2*(1/lam^2 + i/(17000*lam)))"
          + " + 0.94/468*(exp(-i*pi/4)/(1/468 - 1/lam - i/2300) + exp(i*pi/4)/(1/468 + 1/lam + i/2300))"
          + " + 1.36/331*(exp(-i*pi/4)/(1/331 - 1/lam - i/940) + exp(i*pi/4)/(1/331 + 1/lam + i/940)))";
        model.func().create("au_re", "Analytic");
        model.func("au_re").set("funcname", "epsAu_re");
        model.func("au_re").set("args", new String[]{"lam"});
        model.func("au_re").set("expr", "real" + et);
        model.func().create("au_im", "Analytic");
        model.func("au_im").set("funcname", "epsAu_im");
        model.func("au_im").set("args", new String[]{"lam"});
        model.func("au_im").set("expr", "imag" + et);
        auDone = true;
      }
      lastNK = new double[]{0.5, 2.0};
      return "epsAu_re(lam_nm) - i*epsAu_im(lam_nm)";
    }
    if (spec.startsWith("nk:")) {
      String path = BASE + spec.substring(3).trim();
      List<String[]> rows = new ArrayList<>();
      BufferedReader br = new BufferedReader(new FileReader(path));
      String s;
      while ((s = br.readLine()) != null) {
        s = s.trim(); if (s.isEmpty() || s.startsWith("#") || s.startsWith("%")) continue;
        String[] t = s.split("[\\s,;]+"); if (t.length < 3) continue;
        try { Double.parseDouble(t[0]); } catch (NumberFormatException e) { continue; }
        rows.add(new String[]{t[0], t[1], t[2]});
      }
      br.close();
      double l0 = Double.parseDouble(rows.get(0)[0]), l1 = Double.parseDouble(rows.get(rows.size() - 1)[0]);
      if (lamMin < Math.min(l0, l1) || lamMax > Math.max(l0, l1))
        log.println("WARN " + spec + ": table range " + l0 + "-" + l1 + " nm does not cover " + lamMin + "-" + lamMax + " nm (constant extrapolation)");
      String tag = "nk" + (nkCount++);
      String[][] tn = new String[rows.size()][2], tk = new String[rows.size()][2];
      double best = 1e9;
      for (int q = 0; q < rows.size(); q++) {
        tn[q][0] = rows.get(q)[0]; tn[q][1] = rows.get(q)[1];
        tk[q][0] = rows.get(q)[0]; tk[q][1] = rows.get(q)[2];
        double d = Math.abs(Double.parseDouble(rows.get(q)[0]) - lamMin);
        if (d < best) { best = d; lastNK = new double[]{Double.parseDouble(rows.get(q)[1]), Double.parseDouble(rows.get(q)[2])}; }
      }
      for (String[] fk : new String[][]{{tag + "_n", "n"}, {tag + "_k", "k"}}) {
        model.func().create(fk[0], "Interpolation");
        model.func(fk[0]).label(spec + " (" + fk[1] + ")");
        model.func(fk[0]).set("funcname", fk[0]);
        model.func(fk[0]).set("table", fk[1].equals("n") ? tn : tk);
        try { model.func(fk[0]).set("interp", "linear"); } catch (Exception e) { log.println("WARN interp: " + e.getMessage()); }   // same as Python
        try { model.func(fk[0]).set("extrap", "const"); } catch (Exception e) { log.println("WARN extrap: " + e.getMessage()); }
      }
      log.println("material " + spec + ": " + rows.size() + " points, " + l0 + "-" + l1 + " nm -> functions " + tag + "_n, " + tag + "_k");
      return "(" + tag + "_n(lam_nm) - i*" + tag + "_k(lam_nm))^2";
    }
    double n = Double.parseDouble(spec);
    lastNK = new double[]{n, 0};
    return "(" + spec + ")^2";
  }
  static String imagEps(String epsExpr) {   // Im part with the exp(-iwt) sign (positive for losses)
    return "(-imag(" + epsExpr + "))";
  }


  public static void main(String[] args) { run(); }
}
