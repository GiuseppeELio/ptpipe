/*
 * PT_Particle.java  -  ptpipe COMSOL template, levels L1 + L3 (particle scale, nm)
 *
 * One or more Au nanoparticles in a homogeneous medium:
 *   shape = sphere  : sphere of radius R_np at the origin
 *   shape = rod     : prolate spheroid (semi-axes a_rod, b_rod, b_rod), long axis along x
 *   shape = cluster : spheres read from a text file (x y z R in nm, one particle per line)
 *
 * 1) Electromagnetic Waves, Frequency Domain, scattered-field formulation, spherical PML.
 *    Optional planar substrate (substrate_n, substrate_z or substrate_gap, k_sub, rho_sub, cp_sub): the half-space
 *    z < z_s is filled with the substrate and the background field is the exact Fresnel field of the bare interface
 *    (normal incidence from the medium side, pol 1 or 2); the substrate also enters the thermal problem.
 *    Cluster files may contain disks: lines 'x y z R h' (cylinder of radius R and height h, axis z, centred at z).
 *    sigma_abs = int(Qh)/I0 over the particles; sigma_sca = Poynting flux of the scattered
 *    field through an integration sphere (r_sca); sigma_ext = sum.
 *    pol = 1: k||z, E||x    pol = 2: k||z, E||y    pol = 3: k||x, E||z
 * 2) Heat Transfer in Solids in the EM domain + an outer thermal shell (T = T0 at R_th):
 *    source = emw.Qh * I_phys/I0 inside the particles (linear problem).
 *
 * Particle material (key "material"): "Au" = analytic model of Etchegoin et al., J. Chem. Phys.
 * 125, 164705 (2006), identical to ptpipe.materials.eps_au_etchegoin; "nk:materials/<file>" =
 * tabulated n,k (lambda_nm n k); or a real index. The same data feed the Python references, so
 * COMSOL vs Python compares solvers, not data.
 *
 * Configuration: comsol/particle.cfg (key = value; see comsol/configs/).
 * Output: results/<tag>_*.txt.   Run: comsol/run_validation.sh
 * ROOT: path of the repository; edit the constant below or pass -Dptpipe.root=<path>.
 */

import com.comsol.model.*;
import com.comsol.model.util.*;
import java.io.*;
import java.util.*;

public class PT_Particle {

  // repository root (trailing slash). Edit once, or pass -Dptpipe.root=<path> to the JVM.
  static String BASE = "/path/to/ptpipe/";   // set automatically by run_validation.sh

  public static Model run() {
    try { return runImpl(); } catch (Exception e) { throw new RuntimeException(e); }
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
    if (s.contains(":")) {             // a:step:b
      String[] p = s.split(":");
      double a = Double.parseDouble(p[0]), st = Double.parseDouble(p[1]), b = Double.parseDouble(p[2]);
      int n = (int) Math.floor((b - a) / st + 1e-9) + 1;
      double[] o = new double[n]; for (int i = 0; i < n; i++) o[i] = a + i * st; return o;
    }
    String[] p = s.split(",");
    double[] o = new double[p.length]; for (int i = 0; i < p.length; i++) o[i] = Double.parseDouble(p[i].trim()); return o;
  }

  static Model runImpl() throws Exception {
    try { String r = System.getProperty("ptpipe.root"); if (r != null) BASE = r.endsWith("/") ? r : r + "/"; } catch (Exception e) { }
    Map<String, String> cfg = readCfg(BASE + "comsol/particle.cfg");
    String tag = g(cfg, "tag", "particle");
    String shape = g(cfg, "shape", "sphere");
    PrintWriter log = new PrintWriter(new FileWriter(BASE + "results/" + tag + "_log.txt"), true);
    log.println("cfg: " + cfg);

    double[] lams = list(g(cfg, "lams", "450:10:700"));
    double[] pols = list(g(cfg, "pols", "1"));
    double lamMin = Arrays.stream(lams).min().getAsDouble(), lamMax = Arrays.stream(lams).max().getAsDouble();
    double lamHeat = Double.parseDouble(g(cfg, "lam_heat", "530"));
    int polHeat = (int) Double.parseDouble(g(cfg, "pol_heat", "1"));
    lamMin = Math.min(lamMin, lamHeat); lamMax = Math.max(lamMax, lamHeat);

    // particles: x y z R (nm)
    List<double[]> P = new ArrayList<>();
    double R_np = Double.parseDouble(g(cfg, "R_np", "20"));
    double a_rod = Double.parseDouble(g(cfg, "a_rod", "40")), b_rod = Double.parseDouble(g(cfg, "b_rod", "10"));
    if (shape.equals("cluster")) {
      BufferedReader br = new BufferedReader(new FileReader(BASE + "comsol/" + g(cfg, "cluster_file", "cluster.txt")));
      String s;
      while ((s = br.readLine()) != null) {
        s = s.trim(); if (s.isEmpty() || s.startsWith("#") || s.startsWith("%")) continue;
        String[] t = s.split("[\\s,]+");
        P.add(new double[]{Double.parseDouble(t[0]), Double.parseDouble(t[1]), Double.parseDouble(t[2]), Double.parseDouble(t[3]),
                           t.length > 4 ? Double.parseDouble(t[4]) : 0});
      }
      br.close();
    } else if (shape.equals("rod")) {
      P.add(new double[]{0, 0, 0, a_rod, 0});
    } else {
      P.add(new double[]{0, 0, 0, R_np, 0});
    }
    int N = P.size();
    double Rext = 0, Rmin = 1e9;
    for (double[] p : P) { double rb = p[4] > 0 ? Math.sqrt(p[3]*p[3] + p[4]*p[4]/4) : p[3];
      Rext = Math.max(Rext, Math.sqrt(p[0]*p[0] + p[1]*p[1] + p[2]*p[2]) + rb); Rmin = Math.min(Rmin, p[4] > 0 ? Math.min(p[3], p[4] / 2) : p[3]); }
    // ---- optional substrate (half-space z < z_s)
    boolean sub = cfg.containsKey("substrate_n");
    double zs = 0;
    if (sub) {
      double zlow = 1e9;
      for (double[] p : P) zlow = Math.min(zlow, p[2] - (p[4] > 0 ? p[4] / 2 : (shape.equals("rod") ? b_rod : p[3])));
      zs = cfg.containsKey("substrate_z") ? Double.parseDouble(cfg.get("substrate_z")) : zlow - Double.parseDouble(g(cfg, "substrate_gap", "0.5"));
      log.printf(Locale.US, "Substrate: n = %s below z_s = %.3f nm (lowest particle point %.3f nm), k = %s W/m/K%n", cfg.get("substrate_n"), zs, zlow, g(cfg, "k_sub", "1.38"));
      log.println("Substrate: sigma_sca from the integration sphere is approximate (the sphere crosses the interface); sigma_abs and the temperatures are not affected");
    }
    double hNp = shape.equals("rod") ? b_rod / 4 : Rmin / 4;
    if (cfg.containsKey("h_np")) hNp = Double.parseDouble(cfg.get("h_np"));
    log.printf("N = %d particles, R_ext = %.2f nm, h_np = %.2f nm%n", N, Rext, hNp);

    Model model = ModelUtil.create("Model");
    model.modelPath(BASE + "comsol");
    model.label("PT_Particle_" + tag + ".mph");

    // ------------------------------------------------------------------ parameters
    model.param().set("lam0", lamHeat + "[nm]", "Wavelength (swept in the spectrum)");
    model.param().set("lam_nm", "lam0/1[nm]");
    model.param().set("lam_min", lamMin + "[nm]");
    model.param().set("lam_max", lamMax + "[nm]");
    model.param().set("pol", String.valueOf(polHeat), "1: k||z E||x; 2: k||z E||y; 3: k||x E||z");
    model.param().set("n_m", g(cfg, "n_m", "1.33"), "Refractive index of the medium");
    model.param().set("R_np", R_np + "[nm]");
    model.param().set("a_rod", a_rod + "[nm]");
    model.param().set("b_rod", b_rod + "[nm]");
    model.param().set("R_ext", Rext + "[nm]", "Radius enclosing all particles");
    model.param().set("r_sca", "1.1*R_ext + 5[nm]", "Integration sphere for sigma_sca");
    model.param().set("r_EM", "r_sca + " + g(cfg, "em_margin", "0.35") + "*lam_max/n_m", "Inner PML radius");
    model.param().set("t_pml", g(cfg, "pml_lambda", "0.4") + "*lam_max/n_m", "PML thickness");
    model.param().set("r_pml", "r_EM + t_pml");
    model.param().set("R_th", g(cfg, "R_th_factor", "100") + "*r_pml", "Radius of the thermal domain (T = T0)");
    model.param().set("h_np", hNp + "[nm]", "Mesh size in the particles");
    model.param().set("h_em", "lam_min/" + (sub ? "max(" + g(cfg, "n_m", "1.33") + "," + cfg.get("substrate_n") + ")" : "n_m") + "/" + g(cfg, "el_per_lambda", "8"), "Mesh size in the medium (and substrate)");
    model.param().set("E0", "1[V/m]");
    model.param().set("I0", "0.5*n_m*c_const*epsilon0_const*E0^2", "Intensity of the computational field");
    model.param().set("I_phys", g(cfg, "I_phys_Wcm2", "1e5") + "[W/cm^2]", "Intensity used in the thermal problem");
    model.param().set("k_m", "2*pi*n_m/lam0");
    model.param().set("kx_p", "if(pol==3,1,0)");
    model.param().set("kz_p", "if(pol==3,0,1)");
    model.param().set("ex_p", "if(pol==1,1,0)");
    model.param().set("ey_p", "if(pol==2,1,0)");
    model.param().set("ez_p", "if(pol==3,1,0)");
    model.param().set("k_med", g(cfg, "k_med", "0.6") + "[W/(m*K)]", "Thermal conductivity of the medium");
    model.param().set("rho_med", g(cfg, "rho_med", "997") + "[kg/m^3]");
    model.param().set("cp_med", g(cfg, "cp_med", "4180") + "[J/(kg*K)]");
    model.param().set("k_np", g(cfg, "k_np", "314") + "[W/(m*K)]", "Particle thermal conductivity (default Au)");
    model.param().set("rho_np", g(cfg, "rho_np", "19300") + "[kg/m^3]");
    model.param().set("cp_np", g(cfg, "cp_np", "129") + "[J/(kg*K)]");
    model.param().set("T0", "293.15[K]");
    model.param().set("n_s", g(cfg, "substrate_n", g(cfg, "n_m", "1.33")), "Substrate refractive index (= n_m without substrate)");
    model.param().set("z_s", zs + "[nm]", "Substrate surface");
    model.param().set("n_mx", "max(n_m, n_s)");
    model.param().set("k_s", "2*pi*n_s/lam0");
    model.param().set("rF", "(n_m - n_s)/(n_m + n_s)", "Fresnel reflection coefficient (E, normal incidence)");
    model.param().set("tF", "2*n_m/(n_m + n_s)", "Fresnel transmission coefficient");
    model.param().set("k_sub", g(cfg, "k_sub", "1.38") + "[W/(m*K)]", "Substrate thermal conductivity (default glass)");
    model.param().set("rho_sub", g(cfg, "rho_sub", "2203") + "[kg/m^3]");
    model.param().set("cp_sub", g(cfg, "cp_sub", "703") + "[J/(kg*K)]");

    String matSpec = g(cfg, "material", "Au");
    String epsNP = epsExpr(model, matSpec, lamMin, lamMax, log);

    // ------------------------------------------------------------------ geometry (nm)
    model.component().create("comp1", true);
    model.component("comp1").geom().create("geom1", 3);
    model.component("comp1").geom("geom1").lengthUnit("nm");
    sph(model, "s_th", "R_th");
    sph(model, "s_pml", "r_pml");
    sph(model, "s_em", "r_EM");
    sph(model, "s_sca", "r_sca");
    if (shape.equals("rod")) {
      model.component("comp1").geom("geom1").create("p0", "Ellipsoid");
      model.component("comp1").geom("geom1").feature("p0").set("semiaxes", new String[]{"a_rod", "b_rod", "b_rod"});
    } else {
      for (int k = 0; k < N; k++) {
        double[] p = P.get(k);
        if (p[4] > 0) {   // disk: cylinder along z, centred at z
          model.component("comp1").geom("geom1").create("p" + k, "Cylinder");
          model.component("comp1").geom("geom1").feature("p" + k).set("r", p[3] + "");
          model.component("comp1").geom("geom1").feature("p" + k).set("h", p[4] + "");
          model.component("comp1").geom("geom1").feature("p" + k).set("pos", new String[]{p[0] + "", p[1] + "", (p[2] - p[4] / 2) + ""});
        } else {
          model.component("comp1").geom("geom1").create("p" + k, "Sphere");
          model.component("comp1").geom("geom1").feature("p" + k).set("r", p[3] + "");
          model.component("comp1").geom("geom1").feature("p" + k).set("pos", new String[]{p[0] + "", p[1] + "", p[2] + ""});
        }
      }
    }
    // gap refinement: auxiliary spheres (same medium) around every narrow gap, meshed with h_gap
    List<double[]> gapBalls = new ArrayList<>();
    if (cfg.containsKey("h_gap") && !shape.equals("rod")) {
      double gref = Double.parseDouble(g(cfg, "gap_ref", String.valueOf(Rmin / 2)));
      double fb = Double.parseDouble(g(cfg, "gap_ball", "1.5"));
      for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) {
        double[] a = P.get(i), b = P.get(j);
        double d = Math.sqrt(Math.pow(a[0]-b[0], 2) + Math.pow(a[1]-b[1], 2) + Math.pow(a[2]-b[2], 2));
        double gap = d - a[3] - b[3];
        if (gap <= 0 || gap > gref) continue;
        double re = 2 * a[3] * b[3] / (a[3] + b[3]);
        double rg = Math.min(0.5 * gap + fb * Math.sqrt(re * gap), 0.8 * re);
        double t = (a[3] + 0.5 * gap) / d;   // midpoint of the gap on the line of centres
        gapBalls.add(new double[]{a[0] + t*(b[0]-a[0]), a[1] + t*(b[1]-a[1]), a[2] + t*(b[2]-a[2]), rg, gap});
      }
      for (int q = 0; q < gapBalls.size(); q++) {
        double[] gb = gapBalls.get(q);
        model.component("comp1").geom("geom1").create("gb" + q, "Sphere");
        model.component("comp1").geom("geom1").feature("gb" + q).set("r", gb[3] + "");
        model.component("comp1").geom("geom1").feature("gb" + q).set("pos", new String[]{gb[0] + "", gb[1] + "", gb[2] + ""});
        log.printf(Locale.US, "gap ball %d: centre (%.2f, %.2f, %.2f) nm, r = %.2f nm, gap = %.2f nm%n", q, gb[0], gb[1], gb[2], gb[3], gb[4]);
      }
      log.println("Gap refinement: " + gapBalls.size() + " gaps <= " + gref + " nm meshed with h_gap = " + cfg.get("h_gap") + " nm");
    }
    if (sub) {   // half-space below z_s, clipped to the thermal sphere
      double Rth = model.param().evaluate("R_th") * 1e9;
      model.component("comp1").geom("geom1").create("blk_sub", "Block");
      model.component("comp1").geom("geom1").feature("blk_sub").set("size", new String[]{(2.2 * Rth) + "", (2.2 * Rth) + "", (zs + 1.1 * Rth) + ""});
      model.component("comp1").geom("geom1").feature("blk_sub").set("pos", new String[]{(-1.1 * Rth) + "", (-1.1 * Rth) + "", (-1.1 * Rth) + ""});
      sph(model, "s_thc", "R_th");
      model.component("comp1").geom("geom1").create("isub", "Intersection");
      model.component("comp1").geom("geom1").feature("isub").selection("input").set(new String[]{"blk_sub", "s_thc"});
    }
    model.component("comp1").geom("geom1").run("fin");
    log.println("Domains: " + model.component("comp1").geom("geom1").getNDomains());

    // ------------------------------------------------------------------ selections
    String[] pnames = new String[N];
    for (int k = 0; k < N; k++) {
      double[] p = P.get(k);
      double rp = p[4] > 0 ? Math.sqrt(p[3]*p[3] + p[4]*p[4]/4) : p[3];
      double rb = shape.equals("rod") ? a_rod * 1.02 : rp * (gapBalls.isEmpty() ? 1.02 : 1.002);
      ball(model, "sb" + k, 3, p[0], p[1], p[2], rb + "", "Particle " + k);
      pnames[k] = "sb" + k;
    }
    model.component("comp1").selection().create("sel_np", "Union");
    model.component("comp1").selection("sel_np").set("entitydim", 3);
    model.component("comp1").selection("sel_np").set("input", pnames);
    ball(model, "sel_inner", 3, 0, 0, 0, "r_EM*1.001", "Inside r_EM");
    ball(model, "sel_emw", 3, 0, 0, 0, "r_pml*1.001", "EM domain (with PML)");
    model.component("comp1").selection().create("sel_pml", "Difference");
    model.component("comp1").selection("sel_pml").set("entitydim", 3);
    model.component("comp1").selection("sel_pml").set("add", new String[]{"sel_emw"});
    model.component("comp1").selection("sel_pml").set("subtract", new String[]{"sel_inner"});
    model.component("comp1").selection().create("sel_med_in", "Difference");
    model.component("comp1").selection("sel_med_in").set("entitydim", 3);
    model.component("comp1").selection("sel_med_in").set("add", new String[]{"sel_inner"});
    model.component("comp1").selection("sel_med_in").set("subtract", new String[]{"sel_np"});
    model.component("comp1").selection().create("sel_all3", "Explicit");
    model.component("comp1").selection("sel_all3").all();
    model.component("comp1").selection().create("sel_subbox", "Box");
    model.component("comp1").selection("sel_subbox").set("entitydim", 3);
    for (String[] kv : new String[][]{{"xmin", "-1e12"}, {"xmax", "1e12"}, {"ymin", "-1e12"}, {"ymax", "1e12"}, {"zmin", "-1e12"},
                                      {"zmax", sub ? (zs + 1e-3) + "" : "-1e12"}})
      model.component("comp1").selection("sel_subbox").set(kv[0], kv[1]);
    model.component("comp1").selection("sel_subbox").set("condition", "inside");
    model.component("comp1").selection().create("sel_sub", "Difference");   // particles cut by the interface stay metal
    model.component("comp1").selection("sel_sub").label("Substrate (empty without substrate)");
    model.component("comp1").selection("sel_sub").set("entitydim", 3);
    model.component("comp1").selection("sel_sub").set("add", new String[]{"sel_subbox"});
    model.component("comp1").selection("sel_sub").set("subtract", new String[]{"sel_np"});
    model.component("comp1").selection().create("sel_med_all", "Difference");
    model.component("comp1").selection("sel_med_all").set("entitydim", 3);
    model.component("comp1").selection("sel_med_all").set("add", new String[]{"sel_all3"});
    model.component("comp1").selection("sel_med_all").set("subtract", new String[]{"sel_np", "sel_sub"});
    if (sub) try { log.println("Selection sel_sub: " + Arrays.toString(model.component("comp1").selection("sel_sub").entities(3))); } catch (Exception e) { }
    ball(model, "sel_sca_out", 2, 0, 0, 0, "r_sca*1.001", "");
    ball(model, "sel_sca_in", 2, 0, 0, 0, "r_sca*0.999", "");
    model.component("comp1").selection().create("sel_sca", "Difference");
    model.component("comp1").selection("sel_sca").label("Integration sphere for sigma_sca");
    model.component("comp1").selection("sel_sca").set("entitydim", 2);
    model.component("comp1").selection("sel_sca").set("add", new String[]{"sel_sca_out"});
    model.component("comp1").selection("sel_sca").set("subtract", new String[]{"sel_sca_in"});
    if (sub) {   // the substrate plane inside the integration sphere is not part of it (it would add a spurious flux)
      model.component("comp1").selection().create("sel_zs", "Box");
      model.component("comp1").selection("sel_zs").set("entitydim", 2);
      for (String[] kv : new String[][]{{"xmin", "-1e12"}, {"xmax", "1e12"}, {"ymin", "-1e12"}, {"ymax", "1e12"},
                                        {"zmin", (zs - 1e-3) + ""}, {"zmax", (zs + 1e-3) + ""}})
        model.component("comp1").selection("sel_zs").set(kv[0], kv[1]);
      model.component("comp1").selection("sel_zs").set("condition", "inside");
      model.component("comp1").selection("sel_sca").set("subtract", new String[]{"sel_sca_in", "sel_zs"});
    }
    model.component("comp1").selection().create("sel_all", "Explicit");
    model.component("comp1").selection("sel_all").all();
    model.component("comp1").selection().create("sel_ext", "Adjacent");
    model.component("comp1").selection("sel_ext").set("input", new String[]{"sel_all"});
    model.component("comp1").selection("sel_ext").set("outputdim", 2);
    model.component("comp1").selection("sel_ext").set("interior", false);
    model.component("comp1").selection("sel_ext").set("exterior", true);
    try {
      String[] ss = {"sel_np", "sel_inner", "sel_pml", "sel_med_in", "sel_sca", "sel_ext"};
      int[] dd = {3, 3, 3, 3, 2, 2};
      for (int q = 0; q < ss.length; q++) log.println("Selection " + ss[q] + ": " + Arrays.toString(model.component("comp1").selection(ss[q]).entities(dd[q])));
    } catch (Exception e) { log.println("WARN diag: " + e.getMessage()); }

    // ------------------------------------------------------------------ variables and operators
    model.component("comp1").variable().create("var_g");
    if (sub) {   // exact field of the bare interface: incident (-z) + reflected in the medium, transmitted in the substrate
      String f = "if(z > z_s, exp(i*k_m*(z - z_s)) + rF*exp(-i*k_m*(z - z_s)), tF*exp(i*k_s*(z - z_s)))";
      model.component("comp1").variable("var_g").set("Ebx", "E0*ex_p*" + f);
      model.component("comp1").variable("var_g").set("Eby", "E0*ey_p*" + f);
      model.component("comp1").variable("var_g").set("Ebz", "0");
    } else {
      model.component("comp1").variable("var_g").set("Ebx", "E0*ex_p*exp(-i*k_m*(kx_p*x + kz_p*z))");
      model.component("comp1").variable("var_g").set("Eby", "E0*ey_p*exp(-i*k_m*(kx_p*x + kz_p*z))");
      model.component("comp1").variable("var_g").set("Ebz", "E0*ez_p*exp(-i*k_m*(kx_p*x + kz_p*z))");
    }
    model.component("comp1").variable("var_g").set("E2n", "abs(emw.Ex)^2 + abs(emw.Ey)^2 + abs(emw.Ez)^2");
    model.component("comp1").variable("var_g").set("sig_abs", "intop_np(emw.Qh)/I0");
    model.component("comp1").variable("var_g").set("sig_sca",
        "intop_sca(0.5*real((emw.relEy*conj(emw.relHz)-emw.relEz*conj(emw.relHy))*x"
      + " + (emw.relEz*conj(emw.relHx)-emw.relEx*conj(emw.relHz))*y"
      + " + (emw.relEx*conj(emw.relHy)-emw.relEy*conj(emw.relHx))*z)/sqrt(x^2+y^2+z^2))/I0");
    model.component("comp1").variable("var_g").set("P_abs_phys", "intop_np(emw.Qh)*I_phys/I0", "Absorbed power at I_phys");
    // explicit Joule/polarization loss density, valid in the thermal study where emw.freq is undefined
    model.component("comp1").variable().create("var_np");
    model.component("comp1").variable("var_np").selection().geom("geom1", 3);
    model.component("comp1").variable("var_np").selection().named("sel_np");
    model.component("comp1").variable("var_np").set("Q_np",
        "0.5*(2*pi*c_const/lam0)*epsilon0_const*" + imagEps(epsNP) + "*(abs(emw.Ex)^2 + abs(emw.Ey)^2 + abs(emw.Ez)^2)",
        "Heat source density in the particles (= emw.Qh)");
    intop(model, "intop_np", "sel_np");
    intop(model, "intop_sca", "sel_sca");
    for (int k = 0; k < N; k++) {
      intop(model, "ip" + k, "sb" + k);
      model.component("comp1").cpl().create("av" + k, "Average");
      model.component("comp1").cpl("av" + k).set("opname", "av" + k);
      model.component("comp1").cpl("av" + k).selection().named("sb" + k);
    }
    model.component("comp1").cpl().create("max_np", "Maximum");
    model.component("comp1").cpl("max_np").set("opname", "max_np");
    model.component("comp1").cpl("max_np").selection().named("sel_np");

    // ------------------------------------------------------------------ materials
    String one9 = "1";
    model.component("comp1").material().create("mat_med", "Common");
    model.component("comp1").material("mat_med").label("Medium");
    model.component("comp1").material("mat_med").selection().all();
    iso(model, "mat_med", "relpermittivity", "n_m^2");
    iso(model, "mat_med", "relpermeability", one9);
    iso(model, "mat_med", "electricconductivity", "0");
    iso(model, "mat_med", "thermalconductivity", "k_med");
    model.component("comp1").material("mat_med").propertyGroup("def").set("density", "rho_med");
    model.component("comp1").material("mat_med").propertyGroup("def").set("heatcapacity", "cp_med");
    model.component("comp1").material().create("mat_au", "Common");
    model.component("comp1").material("mat_au").label("Particles: " + matSpec);
    model.component("comp1").material("mat_au").selection().named("sel_np");
    iso(model, "mat_au", "relpermittivity", epsNP);
    iso(model, "mat_au", "relpermeability", one9);
    iso(model, "mat_au", "electricconductivity", "0");
    iso(model, "mat_au", "thermalconductivity", "k_np");
    model.component("comp1").material("mat_au").propertyGroup("def").set("density", "rho_np");
    model.component("comp1").material("mat_au").propertyGroup("def").set("heatcapacity", "cp_np");

    if (sub) {
      model.component("comp1").material().create("mat_sub", "Common");
      model.component("comp1").material("mat_sub").label("Substrate");
      model.component("comp1").material("mat_sub").selection().named("sel_sub");
      iso(model, "mat_sub", "relpermittivity", "n_s^2");
      iso(model, "mat_sub", "relpermeability", one9);
      iso(model, "mat_sub", "electricconductivity", "0");
      iso(model, "mat_sub", "thermalconductivity", "k_sub");
      model.component("comp1").material("mat_sub").propertyGroup("def").set("density", "rho_sub");
      model.component("comp1").material("mat_sub").propertyGroup("def").set("heatcapacity", "cp_sub");
    }
    // ------------------------------------------------------------------ PML
    model.component("comp1").coordSystem().create("pml1", "PML");
    model.component("comp1").coordSystem("pml1").selection().named("sel_pml");
    try { model.component("comp1").coordSystem("pml1").set("ScalingType", "Spherical"); } catch (Exception e) { log.println("WARN PML type: " + e.getMessage()); }

    // ------------------------------------------------------------------ EM physics
    model.component("comp1").physics().create("ewfd", "ElectromagneticWaves", "geom1");
    model.component("comp1").physics("ewfd").selection().named("sel_emw");
    try { model.component("comp1").physics("ewfd").prop("BackgroundField").set("SolveFor", "scatteredField"); }
    catch (Exception e) { log.println("WARN SolveFor: " + e.getMessage()); }
    try { model.component("comp1").physics("ewfd").prop("BackgroundField").set("Eb", new String[]{"Ebx", "Eby", "Ebz"}); }
    catch (Exception e) { log.println("WARN Eb: " + e.getMessage()); }

    // ------------------------------------------------------------------ heat transfer
    model.component("comp1").physics().create("ht", "HeatTransfer", "geom1");
    model.component("comp1").physics("ht").feature("init1").set("Tinit", "T0");
    model.component("comp1").physics("ht").create("hs1", "HeatSource", 3);
    model.component("comp1").physics("ht").feature("hs1").label("Absorption (scaled emw.Qh)");
    model.component("comp1").physics("ht").feature("hs1").selection().named("sel_np");
    model.component("comp1").physics("ht").feature("hs1").set("Q0", "Q_np*I_phys/I0");
    model.component("comp1").physics("ht").create("temp1", "TemperatureBoundary", 2);
    model.component("comp1").physics("ht").feature("temp1").selection().named("sel_ext");
    model.component("comp1").physics("ht").feature("temp1").set("T0", "T0");
    // optional interfacial thermal conductance (Kapitza) on the metal/medium boundaries: resistive thin
    // layer of thickness d_K and conductivity G_K*d_K (R = 1/G_K). Property names are dumped to the log
    // and the result is gated against the exact sphere solution (ptpipe.thermal.dT_sphere_kapitza).
    if (cfg.containsKey("G_K")) {
      model.param().set("G_K", cfg.get("G_K") + "[W/(m^2*K)]", "Interfacial thermal conductance");
      model.param().set("d_K", "1[nm]", "Thickness of the equivalent resistive layer");
      model.component("comp1").selection().create("sel_npA", "Adjacent");
      model.component("comp1").selection("sel_npA").set("input", new String[]{"sel_np"});
      model.component("comp1").selection().create("sel_medA", "Adjacent");
      model.component("comp1").selection("sel_medA").set("input", new String[]{"sel_med_all"});
      model.component("comp1").selection().create("sel_if", "Intersection");
      model.component("comp1").selection("sel_if").set("entitydim", 2);
      model.component("comp1").selection("sel_if").set("input", new String[]{"sel_npA", "sel_medA"});
      try { log.println("Selection sel_if: " + Arrays.toString(model.component("comp1").selection("sel_if").entities(2))); } catch (Exception e) { }
      String ft = null;
      for (String type : new String[]{"ThinLayer", "ThermalContact"}) {
        try { model.component("comp1").physics("ht").create("kap", type, 2); ft = type; break; }
        catch (Exception e) { log.println("Kapitza: " + type + " not available (" + e.getMessage() + ")"); }
      }
      if (ft != null) {
        model.component("comp1").physics("ht").feature("kap").selection().named("sel_if");
        // COMSOL 6.4 (dump of the first run): ThinLayer, LayerType = Resistive, ThermalResistanceType =
        // LayerProperties, thickness ds, conductivity ks with ks_mat (from_mat by default: "Undefined material
        // property 'ks'"), rhos/Cp_s likewise; set all to user-defined values (rho, Cp unused in steady state)
        String[][] tries = {{"LayerType", "Resistive"}, {"ThermalResistanceType", "LayerProperties"}, {"ds", "d_K"},
                            {"ks_mat", "userdef"}, {"rhos_mat", "userdef"}, {"rhos", "1000"}, {"Cp_s_mat", "userdef"}, {"Cp_s", "1000"}};
        for (String[] kv : tries) {
          try { model.component("comp1").physics("ht").feature("kap").set(kv[0], kv[1]); log.println("Kapitza " + ft + ": set " + kv[0] + " = " + kv[1]); }
          catch (Exception e) { }
        }
        try { model.component("comp1").physics("ht").feature("kap").set("ks", new String[]{"G_K*d_K", "0", "0", "0", "G_K*d_K", "0", "0", "0", "G_K*d_K"}); log.println("Kapitza: ks set as tensor"); }
        catch (Exception e) {
          try { model.component("comp1").physics("ht").feature("kap").set("ks", "G_K*d_K"); log.println("Kapitza: ks set as scalar"); }
          catch (Exception e2) { log.println("WARN Kapitza ks: " + e2.getMessage()); }
        }
        try {
          for (String q : model.component("comp1").physics("ht").feature("kap").properties()) {
            String v; try { v = model.component("comp1").physics("ht").feature("kap").getString(q); } catch (Exception e) { v = "(array)"; }
            log.println("kap property " + q + " = " + v);
          }
        } catch (Exception e) { log.println("WARN kap dump: " + e.getMessage()); }
      }
    }

    // ------------------------------------------------------------------ mesh
    model.component("comp1").mesh().create("mesh1");
    model.component("comp1").mesh("mesh1").feature("size").set("custom", "on");
    model.component("comp1").mesh("mesh1").feature("size").set("hmax", "R_th/5");
    model.component("comp1").mesh("mesh1").feature("size").set("hmin", "h_np/4");
    model.component("comp1").mesh("mesh1").feature("size").set("hgrad", g(cfg, "hgrad", "1.4"));
    model.component("comp1").mesh("mesh1").create("ftet1", "FreeTet");
    size(model, "sz_np", 3, "sel_np", "h_np");
    if (cfg.containsKey("h_surf")) {   // fine mesh only on the particle surfaces (gaps), coarser inside
      model.param().set("h_surf", cfg.get("h_surf") + "[nm]", "Mesh size on the particle surfaces");
      model.component("comp1").selection().create("sel_np_b", "Adjacent");
      model.component("comp1").selection("sel_np_b").set("input", new String[]{"sel_np"});
      model.component("comp1").selection("sel_np_b").set("outputdim", 2);
      size(model, "sz_surf", 2, "sel_np_b", "h_surf");
    }
    size(model, "sz_in", 3, "sel_med_in", "h_em");
    size(model, "sz_pml", 3, "sel_pml", "h_em");
    if (!gapBalls.isEmpty()) {   // last Size node wins on the gap domains (medium and particle caps)
      model.param().set("h_gap", cfg.get("h_gap") + "[nm]", "Mesh size in the gap regions");
      String[] gn = new String[gapBalls.size()];
      for (int q = 0; q < gapBalls.size(); q++) {
        double[] gb = gapBalls.get(q);
        ball(model, "sg" + q, 3, gb[0], gb[1], gb[2], (gb[3] * 1.002) + "", "");
        gn[q] = "sg" + q;
      }
      model.component("comp1").selection().create("sel_gap", "Union");
      model.component("comp1").selection("sel_gap").set("entitydim", 3);
      model.component("comp1").selection("sel_gap").set("input", gn);
      size(model, "sz_gap", 3, "sel_gap", "h_gap");
      try { log.println("Selection sel_gap: " + Arrays.toString(model.component("comp1").selection("sel_gap").entities(3))); } catch (Exception e) { }
    }
    model.component("comp1").mesh("mesh1").run();
    try { log.println("Mesh elements: " + model.component("comp1").mesh("mesh1").getNumElem()); } catch (Exception e) { }

    // ------------------------------------------------------------------ studies
    model.study().create("std1");
    model.study("std1").create("freq", "Frequency");
    model.study("std1").feature("freq").set("plist", "c_const/lam0");
    model.study("std1").feature("freq").setEntry("activate", "ht", false);
    model.sol().create("sol1"); model.sol("sol1").study("std1"); model.sol("sol1").attach("std1"); model.sol("sol1").createAutoSequence("std1");
    // linear solver: COMSOL's default for this physics is iterative (Krylov + geometric multigrid), fast and
    // light for lossy metals (13-15 iterations for Au). For weakly damped metals near Re(eps) = -eps_m (Ag in
    // the near UV, Al) it can diverge (B2 benchmark: 528 iterations at 350 nm, divergence after 10,000 at
    // 355 nm). solver = auto (default): iterative with a cap on the iterations, switched to the direct solver
    // at the first failure and kept direct afterwards; solver = direct | iterative forces one of the two.
    String solverMode = g(cfg, "solver", "auto");
    String maxIt = g(cfg, "max_lin_iter", "1000");
    describeSolver(model, "sol1", log);
    capIterations(model, "sol1", maxIt, log);
    boolean direct = solverMode.equals("direct");
    if (direct) useDirect(model, "sol1", log);
    // thermal study = two steps in ONE study (frequency domain -> stationary heat): the second step
    // inherits the full EM solution. A separate stationary study pointing to std1 only received the
    // background field (heat source ~1/|E_in/E0|^2 too small), see AGENTS.md.
    model.study().create("std2");
    model.study("std2").create("freq", "Frequency");
    model.study("std2").feature("freq").set("plist", "c_const/lam0");
    model.study("std2").feature("freq").setEntry("activate", "ht", false);
    model.study("std2").create("stat", "Stationary");
    model.study("std2").feature("stat").setEntry("activate", "ewfd", false);

    model.result().dataset().create("dset_em", "Solution");
    model.result().dataset("dset_em").set("solution", "sol1");
    model.result().numerical().create("gev", "EvalGlobal");
    model.result().numerical("gev").set("data", "dset_em");

    // ---- 1) spectra
    PrintWriter sp = new PrintWriter(new FileWriter(BASE + "results/" + tag + "_spectra.txt"));
    sp.println("% lambda_nm  pol  sig_abs_nm2  sig_sca_nm2  sig_ext_nm2");
    for (double pd : pols) {
      int p = (int) pd;
      if (sub && p == 3) { log.println("WARN pol 3 (k along x) is not available with a substrate: skipped"); continue; }
      for (double L : lams) {
        model.param().set("pol", String.valueOf(p));
        model.param().set("lam0", L + "[nm]");
        long t0 = System.currentTimeMillis();
        direct = runWithFallback(model, "sol1", direct, solverMode, L, log);
        double[] v = evalSafe(model, new String[]{"sig_abs", "sig_sca"}, new String[]{"nm^2", "nm^2"}, log);
        sp.printf(Locale.US, "%8.2f %3d %14.6e %14.6e %14.6e%n", L, p, v[0], v[1], v[0] + v[1]);
        sp.flush();
        log.printf(Locale.US, "lam %.1f pol %d: sig_abs %.4e sig_sca %.4e nm^2 (%.0f s)%n", L, p, v[0], v[1], (System.currentTimeMillis() - t0) / 1e3);
      }
    }
    sp.close();

    // ---- 2) field and heat at lam_heat, pol_heat
    model.param().set("pol", String.valueOf(polHeat));
    model.param().set("lam0", lamHeat + "[nm]");
    direct = runWithFallback(model, "sol1", direct, solverMode, lamHeat, log);
    double rEM = model.param().evaluate("r_EM") * 1e9;
    model.result().dataset().create("cl_x", "CutLine3D");
    model.result().dataset("cl_x").set("data", "dset_em");
    model.result().dataset("cl_x").set("genpoints", new double[][]{{-rEM, 0, 0}, {rEM, 0, 0}});
    model.result().export().create("ex_E", "Data");
    model.result().export("ex_E").set("data", "cl_x");
    model.result().export("ex_E").set("expr", new String[]{"E2n/E0^2"});
    model.result().export("ex_E").set("unit", new String[]{"1"});
    model.result().export("ex_E").set("filename", BASE + "results/" + tag + "_E2_xline.txt");
    model.result().export("ex_E").run();

    model.sol().create("sol2"); model.sol("sol2").study("std2"); model.sol("sol2").attach("std2"); model.sol("sol2").createAutoSequence("std2");
    capIterations(model, "sol2", maxIt, log);
    if (direct) useDirect(model, "sol2", log);
    runWithFallback(model, "sol2", direct, solverMode, lamHeat, log);
    model.result().dataset().create("dset_ht", "Solution");
    model.result().dataset("dset_ht").set("solution", "sol2");
    model.result().numerical("gev").set("data", "dset_em");
    double[] em = evalSafe(model, new String[]{"P_abs_phys", "sig_abs", "intop_np(Q_np)/intop_np(emw.Qh)", "intop_np(1)"}, new String[]{"W", "nm^2", "1", "nm^3"}, log);
    log.printf(Locale.US, "check: int(Q_np)/int(emw.Qh) = %.6f (must be 1)%n", em[2]);
    double vAn = 0; for (double[] p : P) vAn += p[4] > 0 ? Math.PI * p[3] * p[3] * p[4] : 4.0 / 3 * Math.PI * p[3] * p[3] * p[3];
    if (shape.equals("rod")) vAn = 4.0 / 3 * Math.PI * a_rod * b_rod * b_rod;
    log.printf(Locale.US, "check: particle volume FEM/analytic = %.4f (selection of the metal, must be ~1)%n", em[3] / vAn);
    String[] dx = {"intop_np(abs(Ex)^2)/intop_np(abs(emw.Ex)^2)", "intop_np(abs(emw.relEx)^2)/intop_np(abs(emw.Ex)^2)"};
    for (String q : dx) log.printf(Locale.US, "diag %s = %.6f%n", q, evalSafe(model, new String[]{q}, new String[]{"1"}, log)[0]);
    model.result().numerical("gev").set("data", "dset_ht");
    double[] tt = evalSafe(model, new String[]{"max_np(T)-T0", "intop_np(Q_np)*I_phys/I0"}, new String[]{"K", "W"}, log);
    log.printf(Locale.US, "check: heat source seen by the thermal study = %.6e W (EM study: %.6e W)%n", tt[1], em[0]);
    if (!(tt[1] > 0.5 * em[0])) log.println("WARN the thermal study does not see the EM heat source");
    double[] th = {em[0], tt[0], em[1]};
    double Rth = model.param().evaluate("R_th");
    PrintWriter tf = new PrintWriter(new FileWriter(BASE + "results/" + tag + "_thermal.txt"));
    tf.println("% lambda_nm pol I_phys_Wcm2 P_abs_W dT_max_K sig_abs_nm2 R_th_m k_med");
    tf.printf(Locale.US, "%8.2f %3d %12.4e %14.6e %14.6e %14.6e %12.4e %8.4f%n", lamHeat, polHeat,
        model.param().evaluate("I_phys") / 1e4, th[0], th[1], th[2], Rth, model.param().evaluate("k_med"));
    tf.close();
    // per particle: x y z R sig_abs_i dT_mean_i
    PrintWriter pf = new PrintWriter(new FileWriter(BASE + "results/" + tag + "_particles.txt"));
    pf.println("% i x_nm y_nm z_nm R_nm sig_abs_i_nm2 dT_mean_K   (lambda = " + lamHeat + " nm, pol = " + polHeat + ")");
    for (int k = 0; k < N; k++) {
      double[] p = P.get(k);
      model.result().numerical("gev").set("data", "dset_em");
      double[] v1 = evalSafe(model, new String[]{"ip" + k + "(emw.Qh)/I0"}, new String[]{"nm^2"}, log);
      model.result().numerical("gev").set("data", "dset_ht");
      double[] v2 = evalSafe(model, new String[]{"av" + k + "(T)-T0"}, new String[]{"K"}, log);
      double[] v = {v1[0], v2[0]};
      pf.printf(Locale.US, "%4d %10.3f %10.3f %10.3f %8.3f %14.6e %14.6e%n", k, p[0], p[1], p[2], p[3], v[0], v[1]);
    }
    pf.close();
    model.result().dataset().create("cl_T", "CutLine3D");
    model.result().dataset("cl_T").set("data", "dset_ht");
    model.result().dataset("cl_T").set("genpoints", new double[][]{{0, 0, 0}, {50 * Rext, 0, 0}});
    model.result().export().create("ex_T", "Data");
    model.result().export("ex_T").set("data", "cl_T");
    model.result().export("ex_T").set("expr", new String[]{"T-T0"});
    model.result().export("ex_T").set("unit", new String[]{"K"});
    model.result().export("ex_T").set("filename", BASE + "results/" + tag + "_T_xline.txt");
    model.result().export("ex_T").run();

    // ---- plots for the GUI
    model.result().create("pg_E", "PlotGroup3D");
    model.result("pg_E").label("|E|^2/E0^2");
    model.result("pg_E").set("data", "dset_em");
    model.result("pg_E").create("slc1", "Slice");
    model.result("pg_E").feature("slc1").set("expr", "E2n/E0^2");
    model.result("pg_E").feature("slc1").set("quickplane", "xy");
    model.result("pg_E").feature("slc1").set("quickznumber", 1);
    model.result().create("pg_T", "PlotGroup3D");
    model.result("pg_T").label("DeltaT");
    model.result("pg_T").set("data", "dset_ht");
    model.result("pg_T").create("slc1", "Slice");
    model.result("pg_T").feature("slc1").set("expr", "T-T0");
    model.result("pg_T").feature("slc1").set("quickplane", "xy");
    model.result("pg_T").feature("slc1").set("quickznumber", 1);
    log.println("END");
    log.close();
    return model;
  }

  // ---------------------------------------------------------------- helper
  static void sph(Model m, String tag, String r) {
    m.component("comp1").geom("geom1").create(tag, "Sphere");
    m.component("comp1").geom("geom1").feature(tag).set("r", r);
  }
  static void ball(Model m, String tag, int dim, double x, double y, double z, String r, String label) {
    m.component("comp1").selection().create(tag, "Ball");
    if (!label.isEmpty()) m.component("comp1").selection(tag).label(label);
    m.component("comp1").selection(tag).set("entitydim", dim);
    m.component("comp1").selection(tag).set("posx", x + "");
    m.component("comp1").selection(tag).set("posy", y + "");
    m.component("comp1").selection(tag).set("posz", z + "");
    m.component("comp1").selection(tag).set("r", r);
    m.component("comp1").selection(tag).set("condition", "inside");
  }
  static void intop(Model m, String tag, String sel) {
    m.component("comp1").cpl().create(tag, "Integration");
    m.component("comp1").cpl(tag).set("opname", tag);
    m.component("comp1").cpl(tag).selection().named(sel);
  }
  static void iso(Model m, String mat, String prop, String v) {
    m.component("comp1").material(mat).propertyGroup("def").set(prop, new String[]{v, "0", "0", "0", v, "0", "0", "0", v});
  }
  static void size(Model m, String tag, int dim, String sel, String hmax) {
    m.component("comp1").mesh("mesh1").feature("ftet1").create(tag, "Size");
    m.component("comp1").mesh("mesh1").feature("ftet1").feature(tag).selection().geom("geom1", dim);
    m.component("comp1").mesh("mesh1").feature("ftet1").feature(tag).selection().named(sel);
    m.component("comp1").mesh("mesh1").feature("ftet1").feature(tag).set("custom", "on");
    m.component("comp1").mesh("mesh1").feature("ftet1").feature(tag).set("hmaxactive", true);
    m.component("comp1").mesh("mesh1").feature("ftet1").feature(tag).set("hmax", hmax);
  }
  // ---------------------------------------------------------------- linear solver helpers
  static String[] solverChildren(Model m, String sol) {
    try { return m.sol(sol).feature("s1").feature().tags(); } catch (Exception e) { return new String[0]; }
  }
  static void describeSolver(Model m, String sol, PrintWriter log) {
    for (String t : solverChildren(m, sol)) {
      try { log.println("solver " + sol + "/s1/" + t + ": " + m.sol(sol).feature("s1").feature(t).getType() + (m.sol(sol).feature("s1").feature(t).isActive() ? " (active)" : "")); }
      catch (Exception e) { }
    }
  }
  static void capIterations(Model m, String sol, String maxIt, PrintWriter log) {
    for (String t : solverChildren(m, sol)) {
      try {
        if (m.sol(sol).feature("s1").feature(t).getType().equals("Iterative")) {
          m.sol(sol).feature("s1").feature(t).set("maxlinit", maxIt);
          log.println("solver " + sol + ": iterative " + t + " capped at " + maxIt + " iterations");
        }
      } catch (Exception e) { log.println("WARN cap iterations " + t + ": " + e.getMessage()); }
    }
  }
  static void useDirect(Model m, String sol, PrintWriter log) {
    String d = null;
    for (String t : solverChildren(m, sol)) {
      try { if (m.sol(sol).feature("s1").feature(t).getType().equals("Direct")) d = t; } catch (Exception e) { }
    }
    try {
      if (d == null) { d = "dPT"; m.sol(sol).feature("s1").create(d, "Direct"); }
      try { m.sol(sol).feature("s1").feature(d).set("linsolver", "pardiso"); } catch (Exception e) { }
      for (String t : solverChildren(m, sol)) {
        try { if (m.sol(sol).feature("s1").feature(t).getType().equals("Iterative")) m.sol(sol).feature("s1").feature(t).active(false); } catch (Exception e) { }
      }
      m.sol(sol).feature("s1").feature(d).active(true);
      log.println("solver " + sol + ": direct (" + d + ") active");
    } catch (Exception e) { log.println("WARN direct solver " + sol + ": " + e.getMessage()); }
  }
  static boolean runWithFallback(Model m, String sol, boolean direct, String mode, double lam, PrintWriter log) {
    try { m.sol(sol).runAll(); return direct; }
    catch (Exception e) {
      if (direct || !mode.equals("auto")) throw new RuntimeException(e);
      log.printf(Locale.US, "WARN iterative solver failed at %.1f nm (%s): switching to the direct solver%n", lam, String.valueOf(e.getMessage()).split("\n")[0]);
      useDirect(m, sol, log);
      if (sol.equals("sol1")) { try { useDirect(m, "sol2", log); } catch (Exception e2) { } }
      m.sol(sol).runAll();
      return true;
    }
  }
  static void sol(Model m, String s, String std) {
    m.sol().create(s); m.sol(s).study(std); m.sol(s).attach(std); m.sol(s).createAutoSequence(std); m.sol(s).runAll();
  }
  static double[] evalSafe(Model m, String[] ex, String[] un, PrintWriter log) {
    double[] out = new double[ex.length];
    for (int k = 0; k < ex.length; k++) {
      try {
        m.result().numerical("gev").set("expr", new String[]{ex[k]});
        m.result().numerical("gev").set("unit", new String[]{un[k]});
        out[k] = m.result().numerical("gev").getReal()[0][0];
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
