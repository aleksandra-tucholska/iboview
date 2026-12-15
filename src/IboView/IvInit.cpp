/* 'iboview [--headless] file.molden init': write save_occup.js and save_virt.js next to the molden file and print its
 * orbital occupations and irreps, without starting the GUI.
 * Camera: principal axes of the heavy atoms (all atoms if <= 2 heavy atoms); planar or 3D: long axis horizontal, view
 * 40 deg off the plane normal; linear: side view 45 deg between the two pi planes; camera 20 bohr from the origin; zoom
 * fits the molecule plus ~6 bohr (same zoom for occupied and virtual orbitals). Same rule as ~/.claude/skills/iboview/scripts/camera.py.
 * set_dir and set_vup must come before set_pos (set_pos divides by the overlap with the current view direction).
 * MO numbers are the molden order, 1-based, as app.show_mo uses them for restricted molden files. */
#include <cmath>
#include <vector>
#include <algorithm>
#include <map>
#include <set>
#include <iostream>
#include <QString>
#include <QStringList>
#include <QFile>
#include <QFileInfo>
#include <QDir>
#include <QTextStream>
#include <QRegularExpression>

namespace {

struct FInitAtom { int Z; double x[3]; };
struct FInitMo { QString Sym, Spin; double Ene, Occ; };

enum FOccClass { OCC_Double, OCC_Single, OCC_Fractional, OCC_Virtual };

bool ReadMolden(QString const &FileName, std::vector<FInitAtom> &Atoms, std::vector<FInitMo> &Mos, QString &Err)
{
   QFile f(FileName);
   if (!f.open(QIODevice::ReadOnly | QIODevice::Text)) { Err = "cannot open " + FileName; return false; }
   QTextStream in(&f);
   QString Section;
   double fUnit = 1.;
   FInitMo Cur; bool HaveCur = false, CurHasCoeffs = false;
   Cur.Ene = 0.; Cur.Occ = 0.;
   while (!in.atEnd()) {
      QString Line = in.readLine().trimmed();
      if (Line.isEmpty()) continue;
      if (Line.startsWith("[")) {
         Section = Line.section(']', 0, 0).mid(1).trimmed().toLower();
         if (Section == "atoms")
            fUnit = Line.toLower().contains("ang")? 1./0.52917721067 : 1.;
         continue;
      }
      if (Section == "atoms") {
         QStringList w = Line.split(QRegularExpression("\\s+"));
         if (w.size() < 6) continue;
         FInitAtom At; At.Z = w[2].toInt();
         for (int i = 0; i < 3; ++ i) At.x[i] = fUnit * w[3+i].toDouble();
         Atoms.push_back(At);
      } else if (Section == "mo") {
         int iEq = Line.indexOf('=');
         if (iEq > 0) {
            if (HaveCur && CurHasCoeffs) { Mos.push_back(Cur); Cur = FInitMo(); Cur.Ene = 0.; Cur.Occ = 0.; CurHasCoeffs = false; }
            HaveCur = true;
            QString Key = Line.left(iEq).trimmed().toLower(), Val = Line.mid(iEq+1).trimmed();
            if (Key == "sym") Cur.Sym = Val;
            else if (Key == "ene") Cur.Ene = Val.toDouble();
            else if (Key == "spin") Cur.Spin = Val;
            else if (Key == "occup") Cur.Occ = Val.toDouble();
         } else if (HaveCur)
            CurHasCoeffs = true;
      }
   }
   if (HaveCur) Mos.push_back(Cur);
   if (Atoms.empty()) { Err = "no [Atoms] section in " + FileName; return false; }
   if (Mos.empty()) { Err = "no [MO] section in " + FileName; return false; }
   return true;
}

// eigenvalues (ascending) and eigenvectors (columns of V) of a symmetric 3x3 matrix, cyclic Jacobi
void Eig3(double A[3][3], double w[3], double V[3][3])
{
   for (int i = 0; i < 3; ++ i) for (int j = 0; j < 3; ++ j) V[i][j] = (i == j)? 1. : 0.;
   for (int iSweep = 0; iSweep < 100; ++ iSweep) {
      double fOff = std::fabs(A[0][1]) + std::fabs(A[0][2]) + std::fabs(A[1][2]);
      if (fOff < 1e-14) break;
      for (int p = 0; p < 2; ++ p) for (int q = p + 1; q < 3; ++ q) {
         if (std::fabs(A[p][q]) < 1e-300) continue;
         double th = 0.5 * std::atan2(2*A[p][q], A[q][q] - A[p][p]), c = std::cos(th), s = std::sin(th);
         for (int k = 0; k < 3; ++ k) { double akp = A[k][p], akq = A[k][q]; A[k][p] = c*akp - s*akq; A[k][q] = s*akp + c*akq; }
         for (int k = 0; k < 3; ++ k) { double apk = A[p][k], aqk = A[q][k]; A[p][k] = c*apk - s*aqk; A[q][k] = s*apk + c*aqk; }
         for (int k = 0; k < 3; ++ k) { double vkp = V[k][p], vkq = V[k][q]; V[k][p] = c*vkp - s*vkq; V[k][q] = s*vkp + c*vkq; }
      }
   }
   int idx[3] = {0, 1, 2};
   for (int i = 0; i < 3; ++ i) for (int j = i + 1; j < 3; ++ j) if (A[idx[j]][idx[j]] < A[idx[i]][idx[i]]) std::swap(idx[i], idx[j]);
   double V2[3][3];
   for (int j = 0; j < 3; ++ j) { w[j] = A[idx[j]][idx[j]]; for (int k = 0; k < 3; ++ k) V2[k][j] = V[k][idx[j]]; }
   for (int i = 0; i < 3; ++ i) for (int j = 0; j < 3; ++ j) V[i][j] = V2[i][j];
}

void Cross(double const *a, double const *b, double *c) { c[0] = a[1]*b[2]-a[2]*b[1]; c[1] = a[2]*b[0]-a[0]*b[2]; c[2] = a[0]*b[1]-a[1]*b[0]; }
double Dot(double const *a, double const *b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }

// camera lines for a picture of Width x Height pixels
bool Normalize(double *v);   // defined with the symmetry code below

QString Camera(std::vector<FInitAtom> const &Atoms, int Width, int Height, double fZoomFactor, QString &Kind)
{
   std::vector<FInitAtom> Heavy;
   for (size_t i = 0; i < Atoms.size(); ++ i) if (Atoms[i].Z > 1) Heavy.push_back(Atoms[i]);
   if (Heavy.size() <= 2) Heavy = Atoms;
   double c[3] = {0,0,0};
   for (size_t i = 0; i < Heavy.size(); ++ i) for (int k = 0; k < 3; ++ k) c[k] += Heavy[i].x[k] / Heavy.size();
   double A[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
   for (size_t i = 0; i < Heavy.size(); ++ i) for (int k = 0; k < 3; ++ k) for (int l = 0; l < 3; ++ l)
      A[k][l] += (Heavy[i].x[k] - c[k]) * (Heavy[i].x[l] - c[l]);
   double w[3], V[3][3];
   Eig3(A, w, V);
   double a1[3], a2[3], n[3], d[3];
   for (int k = 0; k < 3; ++ k) { a1[k] = V[k][2]; a2[k] = V[k][1]; n[k] = V[k][0]; }
   if (w[1] < 1e-3 * w[2]) {
      Kind = "linear";
      for (int k = 0; k < 3; ++ k) d[k] = -(a2[k] + n[k]) / std::sqrt(2.);
   } else if (w[0] < 1e-3 * w[2]) {
      Kind = "planar";
      double t = 40. * M_PI / 180.;
      for (int k = 0; k < 3; ++ k) d[k] = -(std::cos(t) * n[k] + std::sin(t) * a2[k]);
   } else {
      // three-dimensional: the view direction in which the atoms overlap least in projection (sum over atom pairs of
      // exp(-r_perp^2/sigma^2), 600 directions on a half sphere). The principal-axes rule looks straight down an axis
      // of near-isotropic molecules (octahedral clusters), where atoms hide behind each other.
      Kind = "three-dimensional";
      double const fSig2 = 1.2*1.2;
      int const nDir = 600;
      double fBest = 1e300;
      for (int i = 0; i < nDir; ++ i) {
         double z = 1. - (i + 0.5) / nDir, r = std::sqrt(std::max(0., 1. - z*z)), ph = i * M_PI * (3. - std::sqrt(5.));
         double t[3] = {r*std::cos(ph), r*std::sin(ph), z}, f = 0.;
         for (size_t a = 0; a < Atoms.size(); ++ a)
            for (size_t b = a + 1; b < Atoms.size(); ++ b) {
               double x[3] = {Atoms[a].x[0]-Atoms[b].x[0], Atoms[a].x[1]-Atoms[b].x[1], Atoms[a].x[2]-Atoms[b].x[2]};
               double dl = Dot(x, t), p2 = Dot(x, x) - dl*dl;
               f += std::exp(-p2 / fSig2);
            }
         if (f < fBest) { fBest = f; for (int k = 0; k < 3; ++ k) d[k] = -t[k]; }
      }
   }
   double up[3], right[3];
   if (Kind == "three-dimensional") {
      // horizontal: the direction of largest extent of the projected atoms
      double e1[3], e2[3], P[2][2] = {{0,0},{0,0}};
      double ref[3] = {1,0,0};
      if (std::fabs(Dot(ref, d)) > 0.9) { ref[0] = 0; ref[1] = 1; }
      Cross(d, ref, e1); Normalize(e1); Cross(d, e1, e2);
      for (size_t i = 0; i < Atoms.size(); ++ i) {
         double x[3] = {Atoms[i].x[0]-c[0], Atoms[i].x[1]-c[1], Atoms[i].x[2]-c[2]}, p = Dot(x, e1), q = Dot(x, e2);
         P[0][0] += p*p; P[0][1] += p*q; P[1][1] += q*q;
      }
      double th = 0.5 * std::atan2(2*P[0][1], P[0][0] - P[1][1]);
      for (int k = 0; k < 3; ++ k) right[k] = std::cos(th)*e1[k] + std::sin(th)*e2[k];
      Cross(right, d, up);
   } else {
      Cross(a1, d, up);
      double fn = std::sqrt(Dot(up, up));
      for (int k = 0; k < 3; ++ k) up[k] /= fn;
      if (Dot(up, n) < 0) for (int k = 0; k < 3; ++ k) up[k] = -up[k];
      Cross(d, up, right);
   }
   double Rh = 0., Rv = 0.;
   for (size_t i = 0; i < Atoms.size(); ++ i) {
      Rh = std::max(Rh, std::fabs(Dot(Atoms[i].x, right)));
      Rv = std::max(Rv, std::fabs(Dot(Atoms[i].x, up)));
   }
   double fZoom = fZoomFactor * std::min(8. / (Rv + 6.), 8. * Width / double(Height) / (Rh + 6.));
   QString s;
   s += QString("view.set_size(%1,%2);\n").arg(Width).arg(Height);
   s += QString("view.camera.set_dir(%1,%2,%3);\n").arg(d[0], 0, 'f', 5).arg(d[1], 0, 'f', 5).arg(d[2], 0, 'f', 5);
   s += QString("view.camera.set_vup(%1,%2,%3);\n").arg(up[0], 0, 'f', 5).arg(up[1], 0, 'f', 5).arg(up[2], 0, 'f', 5);
   s += QString("view.camera.set_pos(%1,%2,%3);\n").arg(-20*d[0], 0, 'f', 5).arg(-20*d[1], 0, 'f', 5).arg(-20*d[2], 0, 'f', 5);
   s += QString("view.camera.set_zoom(%1);\n").arg(fZoom, 0, 'f', 5);
   return s;
}

QString Canon(QString s) { s.replace("''", "\""); s.replace(QChar(0x2019), "'"); return s; }  // A'' -> A"
QString FileSafe(QString s) { s = Canon(s); s.replace("\"", "pp"); s.replace("'", "p"); return s; }

// point groups with their pyscf/Molpro-style irrep labels (D2h and subgroups, as used by pyscf and Molpro)
struct FGroup { char const *Name; char const *Irreps; };
FGroup const s_Groups[] = {
   {"C1", "A"}, {"Cs", "A' A\""}, {"Ci", "Ag Au"}, {"C2", "A B"},
   {"C2v", "A1 A2 B1 B2"}, {"C2h", "Ag Bg Au Bu"}, {"D2", "A B1 B2 B3"},
   {"D2h", "Ag B1g B2g B3g Au B1u B2u B3u"}};

QString JsStr(QString x) { x.replace("\\", "\\\\"); x.replace("\"", "\\\""); return "\"" + x + "\""; }

QString Script(QString const &Header, QString const &Camera, bool Virtual, std::vector<int> const &Sel,
   std::vector<FInitMo> const &Mos, bool HaveSym, QString const &PngBase, QString const &SymBlock)
{
   QString Kind = Virtual? "virtual" : "occupied";
   QString s;
   s += QString("// orbitals to plot: MOs i0 ... i1 (molden order, 1-based)\n"
                "var i0 = %1;\nvar i1 = %2;\n\n").arg(Sel.empty()? 1 : Sel.front()).arg(Sel.empty()? 1 : Sel.back());
   s += QString("// or from the command line, i0/i1 then unused:\n"
                "//    iboview <molden> <this script> 20 50   -> MOs 20 ... 50 (one number: that MO only)\n"
                "//    iboview <molden> <this script> B1g 10  -> the 10 %1 orbitals of irrep B1g (fewer if there are fewer)\n\n")
        .arg(Virtual? "lowest virtual" : "highest occupied");
   s += Header;
   if (Virtual) s += "view.iso_threshold = 30;\n";
   s += "view.atom_scale = 20;\nview.label_elements = false;\nview.label_elements_c = false;\nview.label_elements_h = false;\n"
        "view.save_alpha = false;\nview.crop_images = false;\n";
   s += Camera;
   // per-orbital data for the irrep selection (beta orbitals of an unrestricted molden: occupation -1, never selected)
   QStringList Ir, Lab, Oc;
   for (size_t i = 0; i < Mos.size(); ++ i) {
      Ir << JsStr(FileSafe(Mos[i].Sym));
      Lab << JsStr(Canon(Mos[i].Sym));
      Oc << ((Mos[i].Spin.toLower() == "beta")? QString("-1") : QString::number(Mos[i].Occ, 'g', 6));
   }
   s += "\n// written by init: irrep (file-safe and as in the molden) and occupation of every MO, index = MO - 1\n";
   s += "var irreps = [" + Ir.join(",") + "];\n";
   s += "var labels = [" + Lab.join(",") + "];\n";
   s += "var occ = [" + Oc.join(",") + "];\n\n";
   s += QString(
      "var list = [];\n"
      "if (args.length >= 1 && /^\\d+$/.test(args[0]) && irreps.indexOf(args[0]) < 0 && labels.indexOf(args[0]) < 0) {\n"
      "   var a = parseInt(args[0]), b = (args.length >= 2)? Math.min(parseInt(args[1]), occ.length) : a;\n"
      "   for (var i = a; i <= b; ++i) list.push(i);\n"
      "   print(\"MOs \" + a + \" - \" + b + \": \" + list.length + \" orbital(s)\");\n"
      "} else if (args.length >= 1) {\n"
      "   var sym = args[0], n = (args.length >= 2)? parseInt(args[1]) : occ.length;\n"
      "   var sel = [];\n"
      "   for (var k = 0; k < occ.length; ++k)\n"
      "      if ((irreps[k] == sym || labels[k] == sym) && %1) sel.push(k + 1);\n"
      "   %2\n"
      "   print(\"irrep \" + sym + \": \" + list.length + \" %3 orbital(s): \" + list.join(\" \"));\n"
      "} else {\n"
      "   for (var i = i0; i <= i1; ++i) list.push(i);\n"
      "}\n"
      "var mos = [];\n"
      "for (var i = 0; i < list.length; ++i) {\n"
      "   mos.push([list[i], 0x99ff66c9,0x99ff7d66]);\n"
      "}\n")
      .arg(Virtual? "occ[k] >= 0 && occ[k] < 1e-3" : "occ[k] >= 1e-3",
           Virtual? "list = sel.slice(0, n);" : "list = sel.slice(Math.max(0, sel.length - n)).reverse();",
           Kind);
   s += SymBlock + "\n";
   s += "for (var iiMo = 0; iiMo < mos.length; ++ iiMo) {\n   var mo = mos[iiMo];\n"
        "   var iMo = mo[0];\n   app.show_mo(mo[0], mo[1], mo[2]);\n\n"
        "   for (var iFrame = 0; iFrame < doc.num_frames(); ++iFrame) {\n      app.set_frame(iFrame);\n      var frame = app.frame();\n";
   if (HaveSym)
      s += "      var filename = format(\"" + PngBase + "_mo{0}_{1}.png\", fmti(\"%02i\",iMo), irreps[iMo-1], fmti(\"%03i\",iFrame));\n";
   else
      s += "      var filename = format(\"" + PngBase + "_mo{0}.png\", fmti(\"%02i\",iMo), fmti(\"%03i\",iFrame));\n";
   s += "      print(\"saving: \" + filename);\n      view.save_png(filename);\n   }\n   app.hide_mo(mo[0]);\n}\n\napp.quit();\n\n// kate: syntax javascript;\n";
   return s;
}

} // namespace


// symmetry elements from the geometry: an operation (rotation C_n, reflection, inversion, improper rotation) is a
// symmetry element if it maps every atom onto an atom of the same element within fSymTol (bohr). Candidate directions:
// principal axes, atom directions, and midpoints, differences and cross products of atom pairs (relative to the
// centroid, which every symmetry operation keeps fixed).
namespace {
double const fSymTol = 0.05;

struct FSymElem {
   enum FType { Axis, Plane } Type;
   int Order;            // axis: n of C_n (0 = C_inf for linear molecules); plane: 0
   double v[3];          // axis direction or plane normal (unit)
   char Kind;            // axis: 'p' principal, 'o' other; plane: 'h' perpendicular to the principal axis, 'v' containing it, 'g' generic
};

void Rot(double const *a, double th, double R[3][3])
{
   double c = std::cos(th), s = std::sin(th), t = 1. - c;
   R[0][0] = t*a[0]*a[0] + c;      R[0][1] = t*a[0]*a[1] - s*a[2]; R[0][2] = t*a[0]*a[2] + s*a[1];
   R[1][0] = t*a[0]*a[1] + s*a[2]; R[1][1] = t*a[1]*a[1] + c;      R[1][2] = t*a[1]*a[2] - s*a[0];
   R[2][0] = t*a[0]*a[2] - s*a[1]; R[2][1] = t*a[1]*a[2] + s*a[0]; R[2][2] = t*a[2]*a[2] + c;
}

void Refl(double const *n, double R[3][3])
{
   for (int i = 0; i < 3; ++ i) for (int j = 0; j < 3; ++ j) R[i][j] = (i == j? 1. : 0.) - 2*n[i]*n[j];
}

void MatMul(double A[3][3], double B[3][3], double C[3][3])
{
   for (int i = 0; i < 3; ++ i) for (int j = 0; j < 3; ++ j) { C[i][j] = 0; for (int k = 0; k < 3; ++ k) C[i][j] += A[i][k]*B[k][j]; }
}

bool MapsOnto(std::vector<FInitAtom> const &At, double const *c, double R[3][3])
{
   for (size_t i = 0; i < At.size(); ++ i) {
      double x[3], y[3];
      for (int k = 0; k < 3; ++ k) x[k] = At[i].x[k] - c[k];
      for (int k = 0; k < 3; ++ k) y[k] = c[k] + R[k][0]*x[0] + R[k][1]*x[1] + R[k][2]*x[2];
      bool Found = false;
      for (size_t j = 0; j < At.size() && !Found; ++ j) {
         if (At[j].Z != At[i].Z) continue;
         double d2 = 0;
         for (int k = 0; k < 3; ++ k) d2 += (y[k] - At[j].x[k]) * (y[k] - At[j].x[k]);
         Found = d2 < fSymTol*fSymTol;
      }
      if (!Found) return false;
   }
   return true;
}

bool Normalize(double *v) { double f = std::sqrt(Dot(v, v)); if (f < 1e-6) return false; for (int k = 0; k < 3; ++ k) v[k] /= f; return true; }
bool Parallel(double const *a, double const *b) { return std::fabs(Dot(a, b)) > 1. - 1e-6; }
bool Perpendicular(double const *a, double const *b) { return std::fabs(Dot(a, b)) < 1e-3; }

// returns the Schoenflies symbol; Elems gets the axes (highest order per direction) and the mirror planes
QString FindSymmetry(std::vector<FInitAtom> const &At, double *c, std::vector<FSymElem> &Elems, bool &Inversion)
{
   Elems.clear();
   c[0] = c[1] = c[2] = 0.;
   for (size_t i = 0; i < At.size(); ++ i) for (int k = 0; k < 3; ++ k) c[k] += At[i].x[k] / At.size();
   double I[3][3] = {{-1,0,0},{0,-1,0},{0,0,-1}};
   Inversion = MapsOnto(At, c, I);
   // principal axes of the atom positions
   double A[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
   for (size_t i = 0; i < At.size(); ++ i) for (int k = 0; k < 3; ++ k) for (int l = 0; l < 3; ++ l)
      A[k][l] += (At[i].x[k] - c[k]) * (At[i].x[l] - c[l]);
   double w[3], V[3][3];
   Eig3(A, w, V);
   if (At.size() == 1) return "atom (SO3)";
   if (w[1] < 1e-6 * std::max(w[2], 1e-12)) {   // linear
      FSymElem e; e.Type = FSymElem::Axis; e.Order = 0; e.Kind = 'p';
      for (int k = 0; k < 3; ++ k) e.v[k] = V[k][2];
      Elems.push_back(e);
      if (Inversion) { e.Type = FSymElem::Plane; e.Kind = 'h'; Elems.push_back(e); }
      return Inversion? "Dooh" : "Coov";
   }
   std::vector<std::vector<double> > Cand;
   auto Add = [&](double x, double y, double z) { double v[3] = {x, y, z}; if (Normalize(v)) Cand.push_back(std::vector<double>(v, v + 3)); };
   for (int k = 0; k < 3; ++ k) Add(V[0][k], V[1][k], V[2][k]);
   for (size_t i = 0; i < At.size(); ++ i) {
      double xi[3] = {At[i].x[0]-c[0], At[i].x[1]-c[1], At[i].x[2]-c[2]};
      Add(xi[0], xi[1], xi[2]);
      for (size_t j = i + 1; j < At.size(); ++ j) {
         double xj[3] = {At[j].x[0]-c[0], At[j].x[1]-c[1], At[j].x[2]-c[2]}, cr[3];
         Cross(xi, xj, cr);
         Add(cr[0], cr[1], cr[2]);
         if (At[i].Z != At[j].Z) continue;
         Add(xi[0]+xj[0], xi[1]+xj[1], xi[2]+xj[2]);
         Add(xi[0]-xj[0], xi[1]-xj[1], xi[2]-xj[2]);
      }
   }
   std::vector<std::vector<double> > Dirs;   // unique directions
   for (size_t i = 0; i < Cand.size(); ++ i) {
      bool New = true;
      for (size_t j = 0; j < Dirs.size() && New; ++ j) if (Parallel(&Cand[i][0], &Dirs[j][0])) New = false;
      if (New) Dirs.push_back(Cand[i]);
   }
   // second round: sums and differences of the axes found (cube diagonals = C3 of cubic groups)
   for (size_t iRound = 0; iRound < 2; ++ iRound) {
   if (iRound == 1) {
      std::vector<std::vector<double> > Ax;
      for (size_t i = 0; i < Elems.size(); ++ i) if (Elems[i].Type == FSymElem::Axis) Ax.push_back(std::vector<double>(Elems[i].v, Elems[i].v + 3));
      size_t nOld = Dirs.size();
      auto Push = [&](double x, double y, double z) {
         double v[3] = {x, y, z};
         if (!Normalize(v)) return;
         for (size_t j = 0; j < Dirs.size(); ++ j) if (Parallel(v, &Dirs[j][0])) return;
         Dirs.push_back(std::vector<double>(v, v + 3));
      };
      for (size_t i = 0; i < Ax.size(); ++ i) for (size_t j = i + 1; j < Ax.size(); ++ j) {
         for (int sj = -1; sj <= 1; sj += 2) Push(Ax[i][0]+sj*Ax[j][0], Ax[i][1]+sj*Ax[j][1], Ax[i][2]+sj*Ax[j][2]);
         for (size_t k = j + 1; k < Ax.size(); ++ k)
            for (int sj = -1; sj <= 1; sj += 2) for (int sk = -1; sk <= 1; sk += 2)
               Push(Ax[i][0]+sj*Ax[j][0]+sk*Ax[k][0], Ax[i][1]+sj*Ax[j][1]+sk*Ax[k][1], Ax[i][2]+sj*Ax[j][2]+sk*Ax[k][2]);
      }
      Dirs.erase(Dirs.begin(), Dirs.begin() + nOld);   // test only the new directions
   }
   for (size_t i = 0; i < Dirs.size(); ++ i) {
      double const *a = &Dirs[i][0];
      double R[3][3];
      for (int n = 8; n >= 2; -- n) {
         Rot(a, 2*M_PI/n, R);
         if (MapsOnto(At, c, R)) {
            FSymElem e; e.Type = FSymElem::Axis; e.Order = n; e.Kind = 'o';
            for (int k = 0; k < 3; ++ k) e.v[k] = a[k];
            Elems.push_back(e);
            break;
         }
      }
      Refl(a, R);
      if (MapsOnto(At, c, R)) {
         FSymElem e; e.Type = FSymElem::Plane; e.Order = 0; e.Kind = 'g';
         for (int k = 0; k < 3; ++ k) e.v[k] = a[k];
         Elems.push_back(e);
      }
   }
   }
   int nMax = 1, nHigh = 0, iPrin = -1, nPlanes = 0;
   bool C4 = false, C5 = false;
   for (size_t i = 0; i < Elems.size(); ++ i) {
      if (Elems[i].Type == FSymElem::Plane) { nPlanes += 1; continue; }
      if (Elems[i].Order > nMax) { nMax = Elems[i].Order; iPrin = int(i); }
      if (Elems[i].Order >= 3) nHigh += 1;
      if (Elems[i].Order == 4) C4 = true;
      if (Elems[i].Order == 5) C5 = true;
   }
   if (nHigh >= 2) {   // cubic groups: no unique principal axis
      if (C5) return Inversion? "Ih" : "I";
      if (C4) return Inversion? "Oh" : "O";
      return Inversion? "Th" : (nPlanes > 0? "Td" : "T");
   }
   if (iPrin < 0) return nPlanes > 0? "Cs" : (Inversion? "Ci" : "C1");
   if (nMax == 2) {   // several C2 axes (D2-type): the principal one is the C2 perpendicular to a mirror plane, if any
      for (size_t i = 0; i < Elems.size(); ++ i)
         if (Elems[i].Type == FSymElem::Axis)
            for (size_t j = 0; j < Elems.size(); ++ j)
               if (Elems[j].Type == FSymElem::Plane && Parallel(Elems[i].v, Elems[j].v)) { iPrin = int(i); i = Elems.size(); break; }
   }
   double const *p = Elems[iPrin].v;
   Elems[iPrin].Kind = 'p';
   int nC2Perp = 0, nPlaneV = 0;
   bool SigmaH = false;
   for (size_t i = 0; i < Elems.size(); ++ i) {
      if (int(i) == iPrin) continue;
      if (Elems[i].Type == FSymElem::Axis && Elems[i].Order == 2 && Perpendicular(Elems[i].v, p)) nC2Perp += 1;
      if (Elems[i].Type == FSymElem::Plane) {
         if (Parallel(Elems[i].v, p)) { SigmaH = true; Elems[i].Kind = 'h'; }
         else if (Perpendicular(Elems[i].v, p)) { nPlaneV += 1; Elems[i].Kind = 'v'; }
      }
   }
   double R[3][3], S[3][3], M[3][3];
   Rot(p, M_PI/nMax, R); Refl(p, S); MatMul(S, R, M);
   bool S2n = MapsOnto(At, c, M);
   QString n = QString::number(nMax);
   if (nC2Perp >= nMax) return SigmaH? "D" + n + "h" : (nPlaneV >= nMax? "D" + n + "d" : "D" + n);
   if (SigmaH) return "C" + n + "h";
   if (nPlaneV >= nMax) return "C" + n + "v";
   if (S2n) return "S" + QString::number(2*nMax);
   return "C" + n;
}

QString Vec(double const *x) { return QString("[%1, %2, %3]").arg(x[0], 0, 'f', 4).arg(x[1], 0, 'f', 4).arg(x[2], 0, 'f', 4); }

// script lines that add the symmetry elements as free objects (axes: lines + labels, planes: translucent rectangles)
QString SymmetryScript(std::vector<FInitAtom> const &At, double const *c, std::vector<FSymElem> const &Elems, QString const &Group)
{
   double R = 0.;
   for (size_t i = 0; i < At.size(); ++ i) {
      double d2 = 0; for (int k = 0; k < 3; ++ k) d2 += (At[i].x[k]-c[k])*(At[i].x[k]-c[k]);
      R = std::max(R, std::sqrt(d2));
   }
   R += 1.5;
   QStringList Obj;
   int nV = 0;
   int nG = 0, nGShown = 0;
   for (size_t e = 0; e < Elems.size(); ++ e) if (Elems[e].Type == FSymElem::Plane) { if (Elems[e].Kind == 'v') nV += 1; if (Elems[e].Kind == 'g') nG += 1; }
   bool HideV = nV > 3;   // many vertical planes (e.g. D6h): written commented out, the picture would be crowded
   bool HideG = nG > 3;   // cubic groups: the first 3 planes shown, the rest commented out
   int nAx = 0, nC2 = 0;
   for (size_t e = 0; e < Elems.size(); ++ e) if (Elems[e].Type == FSymElem::Axis) { nAx += 1; if (Elems[e].Order == 2) nC2 += 1; }
   bool HideC2 = nAx > 7;   // cubic groups: C2 axes commented out, the C4/C3 axes identify the group
   for (size_t e = 0; e < Elems.size(); ++ e) {
      FSymElem const &E = Elems[e];
      if (E.Type == FSymElem::Axis) {
         QString Name = E.Order == 0? "Cinf" : QString("C%1").arg(E.Order);
         char const *Col = (E.Kind == 'p')? "0xffb02020" : "0xff505050";   // lines, labels: 0xAARRGGBB (planes: 0xAABBGGRR)
         double a[3], b[3], l[3];
         for (int k = 0; k < 3; ++ k) { a[k] = c[k] - R*E.v[k]; b[k] = c[k] + R*E.v[k]; l[k] = c[k] + (R + 0.7)*E.v[k]; }
         QString Cm = (HideC2 && E.Order == 2)? "//" : "";
         Obj << QString("%1   FreeLine(%2, %3, {color: %4, width: 0.04}),   // %5%6").arg(Cm, Vec(a), Vec(b), Col, Name, E.Kind == 'p'? " (principal axis)" : "");
         Obj << QString("%1   FreeLabel({text: \"%2\", pos: %3, size: 0.5, color: %4}),").arg(Cm, Name, Vec(l), Col);
      } else {
         // in-plane directions: the principal direction of the atoms with the largest extent in the plane
         double u[3] = {0,0,0}, v[3], best = -1.;
         double A[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
         for (size_t i = 0; i < At.size(); ++ i) for (int k = 0; k < 3; ++ k) for (int l = 0; l < 3; ++ l)
            A[k][l] += (At[i].x[k] - c[k]) * (At[i].x[l] - c[l]);
         double w[3], V[3][3];
         Eig3(A, w, V);
         for (int j = 0; j < 3; ++ j) {
            double t[3] = {V[0][j], V[1][j], V[2][j]}, dn = Dot(t, E.v);
            for (int k = 0; k < 3; ++ k) t[k] -= dn * E.v[k];
            double len = std::sqrt(Dot(t, t)) * std::sqrt(std::max(w[j], 0.));
            if (len > best && Normalize(t)) { best = len; for (int k = 0; k < 3; ++ k) u[k] = t[k]; }
         }
         Cross(E.v, u, v);
         double su = 0, sv = 0;
         for (size_t i = 0; i < At.size(); ++ i) {
            double x[3] = {At[i].x[0]-c[0], At[i].x[1]-c[1], At[i].x[2]-c[2]};
            su = std::max(su, std::fabs(Dot(x, u)));
            sv = std::max(sv, std::fabs(Dot(x, v)));
         }
         su += 1.5; sv += 1.5;   // margin; a plane perpendicular to a flat molecule would otherwise be a thin strip
         su = std::max(su, 0.6*sv); sv = std::max(sv, 0.6*su);
         char const *Col = (E.Kind == 'h')? "0x30ff9040" : (E.Kind == 'v')? "0x3040c060" : "0x30ff9040";
         char const *Name = (E.Kind == 'h')? "sigma_h (blue)" : (E.Kind == 'v')? "sigma_v / sigma_d (green)" : "mirror plane (blue)";
         Obj << QString("%1   FreePlane({center: %2, normal: %3, u: %4, size_u: %5, size_v: %6, color: %7}),   // %8")
            .arg(((HideV && E.Kind == 'v') || (HideG && E.Kind == 'g' && nGShown++ >= 3))? "//" : "", Vec(c), Vec(E.v), Vec(u)).arg(su, 0, 'f', 2).arg(sv, 0, 'f', 2).arg(Col, Name);
      }
   }
   if (Obj.isEmpty()) return QString();
   for (int i = Obj.size() - 1; i >= 0; -- i)   // no comma after the last active object
      if (!Obj[i].startsWith("//")) { Obj[i].replace(QRegularExpression(",(   //.*)?$"), "\\1"); break; }
   if (HideV)
      Obj.prepend(QString("   // %1 sigma_v/sigma_d planes are commented out below (crowded picture); remove the // to show them").arg(nV));
   if (HideC2)
      Obj.prepend(QString("   // the %1 C2 axes are commented out below (crowded picture); remove the // to show them").arg(nC2));
   if (HideG)
      Obj.prepend(QString("   // %1 of the %2 mirror planes are commented out below (crowded picture); remove the // to show them").arg(nG - 3).arg(nG));
   return "\n// symmetry elements of the molecule (point group " + Group + ", from the geometry), drawn only when IboView runs\n"
          "// with --symel; deleting a line hides one element. Axes: red = principal, grey = others;\n"
          "// planes: blue = sigma_h, green = sigma_v/d\n"
          "if (symel) app.frame().add_objects([\n" + Obj.join("\n") + "\n]);\n";
}
} // namespace


// terminal layout: a framed header, then sections with a title and a rule, columns padded to fixed widths
namespace {
int const nWidth = 72;
QString Rep(QString const &c, int n) { return c.repeated(std::max(n, 0)); }
QString Pad(QString const &s, int n) { return s.leftJustified(n, ' '); }
QString PadR(QString const &s, int n) { return s.rightJustified(n, ' '); }
QString Span(int a, int b) { return (a == b)? QString::number(a) : QString("%1 – %2").arg(a).arg(b); }
std::vector<std::pair<int,int> > Spans(std::vector<int> const &Idx)
{
   std::vector<std::pair<int,int> > r;
   for (size_t i = 0; i < Idx.size(); ) {
      size_t j = i;
      while (j + 1 < Idx.size() && Idx[j+1] == Idx[j] + 1) ++ j;
      r.push_back(std::make_pair(Idx[i], Idx[j]));
      i = j + 1;
   }
   return r;
}
void Box(QTextStream &out, QStringList const &Lines)
{
   QString const V = QString::fromUtf8("│");
   out << QString::fromUtf8("╭") << Rep("─", nWidth - 2) << QString::fromUtf8("╮") << "\n";
   int const w = nWidth - 4;
   for (QString l : Lines) {
      QStringList Parts;   // long lines (paths) are broken after a '/'
      while (l.size() > w) {
         int k = l.lastIndexOf('/', w - 1);
         if (k <= 0) k = w - 1;
         Parts << l.left(k + 1);
         l = l.mid(k + 1);
      }
      Parts << l;
      for (QString t : Parts) out << V << "  " << Pad(t, w) << V << "\n";
   }
   out << QString::fromUtf8("╰") << Rep("─", nWidth - 2) << QString::fromUtf8("╯") << "\n";
}
void Section(QTextStream &out, QString const &Title)
{
   out << "\n  " << Title << "\n  " << Rep("─", nWidth - 4) << "\n";
}
} // namespace


int IvInitScripts(QStringList const &Args)
{
   QString Molden;
   for (int i = 0; i < Args.size(); ++ i)
      if (Args[i] != "init") { Molden = Args[i]; break; }
   if (Molden.isEmpty()) { std::cerr << "usage: iboview [--headless] file.molden init" << std::endl; return 1; }
   std::vector<FInitAtom> Atoms;
   std::vector<FInitMo> Mos;
   QString Err;
   if (!ReadMolden(Molden, Atoms, Mos, Err)) { std::cerr << "init: " << Err.toStdString() << std::endl; return 1; }
   QFileInfo fi(Molden);
   QString Dir = fi.absolutePath(), Base = fi.completeBaseName();

   bool Unrestricted = false;
   for (size_t i = 0; i < Mos.size(); ++ i) if (Mos[i].Spin.toLower() == "beta") Unrestricted = true;
   std::vector<int> Cls(Mos.size());
   for (size_t i = 0; i < Mos.size(); ++ i) {
      double o = Mos[i].Occ;
      if (o < 1e-3) Cls[i] = OCC_Virtual;
      else if (Unrestricted) Cls[i] = (std::fabs(o - 1.) < 1e-3)? OCC_Single : OCC_Fractional;
      else if (o > 1.999) Cls[i] = OCC_Double;
      else if (std::fabs(o - 1.) < 1e-3) Cls[i] = OCC_Single;
      else Cls[i] = OCC_Fractional;
   }
   QTextStream out(stdout);
   out << "\n";
   Box(out, QStringList() << "IboView init" << ""
      << fi.fileName() + QString("   ·   %1 atoms   ·   %2 orbitals").arg(Atoms.size()).arg(Mos.size())
         + (Unrestricted? "   ·   unrestricted" : "")
      << fi.absolutePath());

   // orbitals
   Section(out, "ORBITALS");
   out << "    " << Pad("MOs", 18) << Pad("", 26) << PadR("count", 8) << "\n\n";
   char const *ClsName[] = {"doubly occupied", "singly occupied", "fractionally occupied", "virtual"};
   std::vector<int> Frac;
   for (int iSpin = 0; iSpin < (Unrestricted? 2 : 1); ++ iSpin) {
      if (Unrestricted) out << "    " << (iSpin == 0? "alpha" : "beta") << "\n";
      for (int c = 0; c < 4; ++ c) {
         std::vector<int> Idx;
         for (size_t i = 0; i < Mos.size(); ++ i)
            if (Cls[i] == c && (!Unrestricted || (Mos[i].Spin.toLower() == "beta") == (iSpin == 1))) Idx.push_back(int(i) + 1);
         if (Idx.empty()) continue;
         if (c == OCC_Fractional) Frac.insert(Frac.end(), Idx.begin(), Idx.end());
         QString Name = (Unrestricted && c == OCC_Single)? "occupied" : ClsName[c];
         std::vector<std::pair<int,int> > sp = Spans(Idx);
         for (size_t k = 0; k < sp.size(); ++ k)
            out << "    " << Pad(Span(sp[k].first, sp[k].second), 18) << Pad(k == 0? Name : "", 26)
                << PadR(k == 0? QString::number(Idx.size()) : "", 8) << "\n";
      }
      if (Unrestricted && iSpin == 0) out << "\n";
   }
   if (!Frac.empty()) {
      out << "\n    fractional occupations\n";
      for (size_t k = 0; k < Frac.size(); k += 4) {
         out << "     ";
         for (size_t l = k; l < std::min(k + 4, Frac.size()); ++ l)
            out << PadR(QString::number(Frac[l]), 5) << "  " << Pad(QString::number(Mos[Frac[l]-1].Occ, 'f', 3), 9);
         out << "\n";
      }
   }

   // symmetry from the geometry
   Section(out, "SYMMETRY");
   double Center[3];
   std::vector<FSymElem> Elems;
   bool Inversion = false;
   QString Group = FindSymmetry(Atoms, Center, Elems, Inversion);
   std::stable_sort(Elems.begin(), Elems.end(), [](FSymElem const &a, FSymElem const &b) {
      // principal axis, other axes by order, then sigma_h, sigma_v, other planes
      auto Rank = [](FSymElem const &e) { return e.Type == FSymElem::Axis? (e.Kind == 'p'? 0 : 10 - e.Order) : (e.Kind == 'h'? 20 : e.Kind == 'v'? 21 : 22); };
      return Rank(a) < Rank(b);
   });
   {
      std::map<QString, int> Count;
      QStringList Order;
      for (size_t i = 0; i < Elems.size(); ++ i) {
         FSymElem const &E = Elems[i];
         QString Name = (E.Type == FSymElem::Axis)? (E.Order == 0? QString("Cinf") : QString("C%1").arg(E.Order))
            : (E.Kind == 'h'? QString::fromUtf8("σh") : E.Kind == 'v'? QString::fromUtf8("σv/σd") : QString::fromUtf8("σ"));
         if (!Count.count(Name)) Order << Name;
         Count[Name] += 1;
      }
      QStringList El;
      for (QString Name : Order) El << (Count[Name] > 1? QString("%1 %2").arg(Count[Name]).arg(Name) : Name);
      if (Inversion) El << "i";
      out << "    " << Pad("molecule", 16) << Group << QString("   (from the geometry, tolerance %1 bohr)").arg(fSymTol) << "\n";
      out << "    " << Pad("elements", 16) << (El.isEmpty()? QString("none") : El.join(", ")) << "\n";
   }
   QString SymBlock = SymmetryScript(Atoms, Center, Elems, Group);

   // symmetry from the Sym= labels
   bool HaveSym = false;
   std::map<QString, int> nPerIrrep;
   std::map<QString, std::vector<int> > nClsPerIrrep;
   for (size_t i = 0; i < Mos.size(); ++ i) {
      QString s = Canon(Mos[i].Sym);
      if (s.isEmpty()) continue;
      HaveSym = true;
      nPerIrrep[s] += 1;
      std::vector<int> &v = nClsPerIrrep[s];
      if (v.empty()) v.resize(4, 0);
      v[Cls[i]] += 1;
   }
   if (!HaveSym || (nPerIrrep.size() == 1 && nPerIrrep.begin()->first.toLower() == "a")) {
      out << "    " << Pad("calculation", 16) << (HaveSym? "C1   (all orbitals in irrep A, no symmetry used)" : "no Sym= labels in the molden file") << "\n";
      HaveSym = HaveSym && nPerIrrep.size() > 1;
   } else {
      std::set<QString> Present;
      for (std::map<QString,int>::const_iterator it = nPerIrrep.begin(); it != nPerIrrep.end(); ++ it) Present.insert(it->first);
      QStringList Exact, Fits;
      for (size_t g = 0; g < sizeof(s_Groups)/sizeof(s_Groups[0]); ++ g) {
         std::set<QString> Ir;
         for (QString x : QString(s_Groups[g].Irreps).split(' ')) Ir.insert(x);
         bool All = true;
         for (std::set<QString>::const_iterator it = Present.begin(); it != Present.end(); ++ it) if (!Ir.count(*it)) All = false;
         if (All) { Fits << s_Groups[g].Name; if (Ir.size() == Present.size()) Exact << s_Groups[g].Name; }
      }
      QRegularExpression Linear("^(A[12][gu]?|E\\d+[gu]?[xy])$"), MolproNum("^\\d+\\.\\d+$");
      bool AllLinear = true, AllMolpro = true;
      for (std::set<QString>::const_iterator it = Present.begin(); it != Present.end(); ++ it) {
         if (!Linear.match(*it).hasMatch()) AllLinear = false;
         if (!MolproNum.match(*it).hasMatch()) AllMolpro = false;
      }
      QString Pg;
      if (!Exact.isEmpty()) Pg = Exact.join(" / ") + "   (named from the irrep labels)";
      else if (AllLinear) Pg = "linear, Dooh or Coov labels";
      else if (AllMolpro) Pg = "Molpro irrep numbers, group not named";
      else if (!Fits.isEmpty()) Pg = "labels fit " + Fits.join(", ") + "   (not every irrep present)";
      else Pg = "labels not recognised";
      out << "    " << Pad("calculation", 16) << Pg << "\n";
      out << "    " << Pad("", 16) << "pyscf and Molpro work in D2h and its subgroups\n\n";
      out << "    " << Pad("irrep", 9) << PadR("total", 8) << PadR("doubly", 10) << PadR("singly", 10)
          << PadR("fract.", 10) << PadR("virtual", 10) << "\n";
      QStringList Order;   // irreps in the group's own order where the group is known, the rest after them
      for (size_t g = 0; g < sizeof(s_Groups)/sizeof(s_Groups[0]); ++ g)
         if (!Exact.isEmpty() && Exact.front() == s_Groups[g].Name) {
            for (QString x : QString(s_Groups[g].Irreps).split(' ')) {
               if (nPerIrrep.count(x)) Order << x;
            }
         }
      for (std::map<QString,int>::const_iterator it = nPerIrrep.begin(); it != nPerIrrep.end(); ++ it)
         if (!Order.contains(it->first)) Order << it->first;
      for (QString Ir : Order) {
         std::vector<int> const &v = nClsPerIrrep[Ir];
         out << "    " << Pad(Ir, 9) << PadR(QString::number(nPerIrrep[Ir]), 8);
         for (int c = 0; c < 4; ++ c) out << PadR(v[c]? QString::number(v[c]) : "·", 10);
         out << "\n";
      }
   }

   // orbitals for the two scripts: the 10 highest occupied, the 10 lowest virtual (alpha block if unrestricted)
   int const nShow = 10;
   std::vector<int> Occ, Vir;
   for (size_t i = 0; i < Mos.size(); ++ i) {
      if (Unrestricted && Mos[i].Spin.toLower() == "beta") continue;
      (Cls[i] == OCC_Virtual? Vir : Occ).push_back(int(i) + 1);
   }
   if (Occ.size() > size_t(nShow)) Occ.erase(Occ.begin(), Occ.end() - nShow);
   if (Vir.size() > size_t(nShow)) Vir.resize(nShow);

   QString Kind;
   QString CamOcc = Camera(Atoms, 2175, 1550, 1.0, Kind), CamVir = Camera(Atoms, 2175, 1550, 1.0, Kind);
   QString Header = "// written by 'iboview " + fi.fileName() + " init'; run with: iboview --headless " + fi.fileName() + " <this script>\n"
      "// camera: " + Kind + " molecule, principal axes of the heavy atoms\n";
   Section(out, "SCRIPTS");
   struct { char const *File; bool Virtual; std::vector<int> *Sel; char const *Png; } Jobs[] = {
      {"save_occup.js", false, &Occ, "_occ"}, {"save_virt.js", true, &Vir, "_virt"}};
   for (int j = 0; j < 2; ++ j) {
      QString Path = QDir(Dir).filePath(Jobs[j].File);
      std::vector<int> const &Sel = *Jobs[j].Sel;
      QString Mo = Sel.empty()? "none" : Span(Sel.front(), Sel.back());
      if (QFileInfo(Path).exists()) {
         out << "    " << Pad(Jobs[j].File, 16) << "exists, not overwritten (delete it to write a new one)\n";
         continue;
      }
      QFile f(Path);
      if (!f.open(QIODevice::WriteOnly | QIODevice::Text)) { out << "    " << Pad(Jobs[j].File, 16) << "cannot write " << Path << "\n"; continue; }
      QTextStream s(&f);
      s << Script(Header, Jobs[j].Virtual? CamVir : CamOcc, Jobs[j].Virtual, Sel, Mos, HaveSym, QDir(Dir).filePath(Base + Jobs[j].Png), SymBlock);
      out << "    " << Pad(Jobs[j].File, 16) << "MOs " << Pad(Mo, 12)
          << (Jobs[j].Virtual? "isosurface 30" : "") << "\n"
          << "    " << Pad("", 16) << QString::fromUtf8("→ ") << Base << Jobs[j].Png << "_moNN" << (HaveSym? "_<irrep>" : "") << ".png\n";
      if (j == 0) out << "\n";
   }
   if (Unrestricted)
      out << "\n    unrestricted molden: the scripts take the alpha block;\n    check in the GUI that the MO numbers match\n";

   Section(out, "RUN");
   out << "    iboview --headless " << fi.fileName() << " save_occup.js\n";
   out << "    iboview --headless " << fi.fileName() << " save_virt.js\n\n";
   out << "    other orbitals: set i0 / i1 at the top of a script, or give a range or an irrep:\n";
   out << "    iboview --headless " << fi.fileName() << " save_occup.js <first MO> <last MO>\n";
   out << "    iboview --headless " << fi.fileName() << " save_occup.js <irrep> <n>\n";
   out << "    add --symel to draw the symmetry elements (axes, mirror planes)\n\n";
   return 0;
}
