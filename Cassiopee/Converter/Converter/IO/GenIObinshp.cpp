/*
    Copyright 2013-2026 ONERA.

    This file is part of Cassiopee.

    Cassiopee is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    Cassiopee is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with Cassiopee.  If not, see <http://www.gnu.org/licenses/>.
*/
// Readers for GIS-type files:
//  - shpread : ESRI shapefile (.shp)                  format "bin_shp"
//  - i2sread : BlueKenue/Telemac ascii lines (.i2s, .i3s)  format "fmt_i2s"
//
// Output conventions (variables are always "x,y,z", z=0 for 2D data):
//  - point / multipoint shapefiles -> ONE structured 1D zone (ni=npts,1,1)
//  - polylines                     -> unstructured BAR zones
//  - polygons                      -> unstructured BAR zones (closed outlines,
//                                     the duplicated closing vertex is removed)
//  - multipatch                    -> unstructured TRI zones (strips and fans)
// The .shx, .dbf and .prj sidecar files are not used.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <vector>
#include <string>
#include <fstream>
#include "GenIO.h"

using namespace std;
using namespace K_FLD;

namespace
{
// Shapefile: if true, all records are merged in one zone (BAR or TRI).
// If false, one zone is created per shapefile record (polylines/polygons).
// Point shapefiles are always merged in a single zone.
const bool SHP_MERGE_RECORDS = false;

//=============================================================================
// Endian-independent decoders (shapefile mixes big and little endian)
//=============================================================================
inline int32_t i32le(const unsigned char* p)
{
  return (int32_t)((uint32_t)p[0] | ((uint32_t)p[1] << 8) |
                   ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24));
}
inline int32_t i32be(const unsigned char* p)
{
  return (int32_t)(((uint32_t)p[0] << 24) | ((uint32_t)p[1] << 16) |
                   ((uint32_t)p[2] << 8) | (uint32_t)p[3]);
}
inline double f64le(const unsigned char* p)
{
  uint64_t u = 0;
  for (int i = 7; i >= 0; i--) u = (u << 8) | (uint64_t)p[i];
  double d; memcpy(&d, &u, sizeof(double));
  return d;
}

//=============================================================================
// Geometry accumulated before being copied in FldArrays
//=============================================================================
struct ZoneBuilder
{
  E_Int nvpe;                  // vertices per element (0: points, 2: BAR, 3: TRI)
  vector<E_Float> x, y, z;
  vector<E_Int> n1, n2, n3;    // connectivity, 1-based

  explicit ZoneBuilder(E_Int nv) : nvpe(nv) {}
  bool empty() const { return x.empty(); }
  void clear()
  {
    x.clear(); y.clear(); z.clear();
    n1.clear(); n2.clear(); n3.clear();
  }
  // returns the 1-based index of the new vertex
  E_Int addPoint(E_Float px, E_Float py, E_Float pz)
  {
    x.push_back(px); y.push_back(py); z.push_back(pz);
    return (E_Int)x.size();
  }
  void addBar(E_Int a, E_Int b) { n1.push_back(a); n2.push_back(b); }
  void addTri(E_Int a, E_Int b, E_Int c)
  { n1.push_back(a); n2.push_back(b); n3.push_back(c); }

  // Add a chain of n points as BAR elements. If closed, the loop is closed
  // (a closing vertex equal to the first one is dropped, not duplicated).
  void addPolyline(const E_Float* px, const E_Float* py, const E_Float* pz,
                   E_Int n, bool closed)
  {
    if (closed && n > 1 && px[0] == px[n-1] && py[0] == py[n-1] &&
        pz[0] == pz[n-1]) n--;
    if (n < 2) return;
    if (closed && n < 3) closed = false;
    E_Int first = (E_Int)x.size() + 1;
    for (E_Int i = 0; i < n; i++) addPoint(px[i], py[i], pz[i]);
    for (E_Int i = 0; i < n-1; i++) addBar(first+i, first+i+1);
    if (closed) addBar(first+n-1, first);
  }
};

char* dupName(const char* s)
{
  char* n = new char[strlen(s)+1];
  strcpy(n, s);
  return n;
}

void copyCoords(const ZoneBuilder& zb, FldArrayF& f)
{
  E_Int np = (E_Int)zb.x.size();
  E_Float* fx = f.begin(1); E_Float* fy = f.begin(2); E_Float* fz = f.begin(3);
  for (E_Int i = 0; i < np; i++) { fx[i] = zb.x[i]; fy[i] = zb.y[i]; fz[i] = zb.z[i]; }
}

void pushStructured(const ZoneBuilder& zb, const char* name,
                    vector<FldArrayF*>& structField,
                    vector<E_Int>& ni, vector<E_Int>& nj, vector<E_Int>& nk,
                    vector<char*>& zoneNames)
{
  FldArrayF* f = new FldArrayF((E_Int)zb.x.size(), 3);
  copyCoords(zb, *f);
  structField.push_back(f);
  ni.push_back((E_Int)zb.x.size()); nj.push_back(1); nk.push_back(1);
  zoneNames.push_back(dupName(name));
}

void pushUnstructured(const ZoneBuilder& zb, const char* name,
                      vector<FldArrayF*>& unstructField,
                      vector<FldArrayI*>& connectivity,
                      vector<E_Int>& eltType, vector<char*>& names)
{
  FldArrayF* f = new FldArrayF((E_Int)zb.x.size(), 3);
  copyCoords(zb, *f);
  E_Int ne = (E_Int)zb.n1.size();
  FldArrayI* cn = new FldArrayI(ne, zb.nvpe);
  E_Int* c1 = cn->begin(1); E_Int* c2 = cn->begin(2);
  for (E_Int i = 0; i < ne; i++) { c1[i] = zb.n1[i]; c2[i] = zb.n2[i]; }
  if (zb.nvpe == 3)
  {
    E_Int* c3 = cn->begin(3);
    for (E_Int i = 0; i < ne; i++) c3[i] = zb.n3[i];
  }
  unstructField.push_back(f);
  connectivity.push_back(cn);
  eltType.push_back(zb.nvpe == 2 ? 1 : 2); // 1: BAR, 2: TRI
  names.push_back(dupName(name));
}

void decodePoints(const unsigned char* xy, const unsigned char* zv, int64_t n,
                  vector<E_Float>& px, vector<E_Float>& py, vector<E_Float>& pz)
{
  px.resize(n); py.resize(n); pz.resize(n);
  for (int64_t i = 0; i < n; i++)
  {
    px[i] = f64le(xy + 16*i);
    py[i] = f64le(xy + 16*i + 8);
    pz[i] = (zv != NULL) ? f64le(zv + 8*i) : 0.;
  }
}

} // anonymous namespace

//=============================================================================
/* shpread: ESRI shapefile (.shp) reader.
   Supported: Point, MultiPoint, PolyLine, Polygon (+Z and +M variants,
   M values are ignored) and MultiPatch (triangle strips and fans only).
   Return 0 if ok, 1 if failed. */
//=============================================================================
E_Int K_IO::GenIO::shpread(
  char* file, char*& varString,
  vector<FldArrayF*>& structField,
  vector<E_Int>& ni, vector<E_Int>& nj, vector<E_Int>& nk,
  vector<FldArrayF*>& unstructField,
  vector<FldArrayI*>& connectivity,
  vector<E_Int>& eltType, vector<char*>& zoneNames)
{
  // Load the whole file
  FILE* ptrFile = fopen(file, "rb");
  if (ptrFile == NULL)
  {
    printf("Warning: shpread: cannot open file %s.\n", file);
    return 1;
  }
  fseek(ptrFile, 0, SEEK_END);
  long fileSize = ftell(ptrFile);
  fseek(ptrFile, 0, SEEK_SET);
  if (fileSize < 100)
  {
    printf("Warning: shpread: %s is too short to be a shapefile.\n", file);
    fclose(ptrFile); return 1;
  }
  vector<unsigned char> buf((size_t)fileSize);
  size_t nread = fread(&buf[0], 1, (size_t)fileSize, ptrFile);
  fclose(ptrFile);
  if (nread != (size_t)fileSize)
  {
    printf("Warning: shpread: error while reading %s.\n", file);
    return 1;
  }

  // Main header (100 bytes): code (BE) 9994, version (LE) 1000, shape type (LE)
  if (i32be(&buf[0]) != 9994)
  {
    printf("Warning: shpread: %s is not a shapefile (bad file code).\n", file);
    return 1;
  }
  if (i32le(&buf[28]) != 1000)
    printf("Warning: shpread: unexpected shapefile version " SF_D_ ".\n",
           (E_Int)i32le(&buf[28]));

  ZoneBuilder ptsB(0), lineB(2), triB(3);
  vector<char*> unsNames; // unstructured zone names (structured come first)
  vector<E_Float> px, py, pz;
  E_Int nNull = 0, nBad = 0, nUnsupported = 0;
  bool warnedRing = false;
  char name[64];

  const size_t fsz = buf.size();
  size_t pos = 100;
  while (pos + 8 <= fsz)
  {
    // Record header: number (BE), content length in 16-bit words (BE)
    E_Int recNum = (E_Int)i32be(&buf[pos]);
    int64_t clen = (int64_t)i32be(&buf[pos+4]) * 2; // bytes
    pos += 8;
    if (clen < 0 || (uint64_t)clen > (uint64_t)(fsz - pos))
    {
      printf("Warning: shpread: file truncated at record " SF_D_ ".\n", recNum);
      break;
    }
    const unsigned char* r = &buf[pos];
    pos += (size_t)clen;
    if (clen < 4) { nBad++; continue; }

    int32_t st = i32le(r);
    bool ok = true;
    switch (st)
    {
      case 0: // null shape
        nNull++;
        break;

      case 1: case 11: case 21: // Point, PointZ, PointM
        if (clen >= 20 && (st != 11 || clen >= 28))
          ptsB.addPoint(f64le(r+4), f64le(r+12), (st == 11) ? f64le(r+20) : 0.);
        else ok = false;
        break;

      case 8: case 18: case 28: // MultiPoint, MultiPointZ, MultiPointM
      {
        if (clen < 40) { ok = false; break; }
        bool hasZ = (st == 18);
        int64_t n = i32le(r+36);
        if (n < 0 || clen < 40 + 16*n + (hasZ ? 16 + 8*n : 0)) { ok = false; break; }
        decodePoints(r+40, hasZ ? r+40+16*n+16 : NULL, n, px, py, pz);
        for (int64_t i = 0; i < n; i++) ptsB.addPoint(px[i], py[i], pz[i]);
        break;
      }

      case 3: case 13: case 23: // PolyLine, PolyLineZ, PolyLineM
      case 5: case 15: case 25: // Polygon, PolygonZ, PolygonM
      {
        bool isPolygon = (st == 5 || st == 15 || st == 25);
        bool hasZ = (st == 13 || st == 15);
        if (clen < 44) { ok = false; break; }
        int64_t np = i32le(r+36), n = i32le(r+40);
        if (np < 0 || n < 0 ||
            clen < 44 + 4*np + 16*n + (hasZ ? 16 + 8*n : 0)) { ok = false; break; }
        const unsigned char* parts = r + 44;
        const unsigned char* xy = r + 44 + 4*np;
        decodePoints(xy, hasZ ? xy+16*n+16 : NULL, n, px, py, pz);
        for (int64_t p = 0; p < np; p++)
        {
          int64_t s = i32le(parts + 4*p);
          int64_t e = (p+1 < np) ? i32le(parts + 4*(p+1)) : n;
          if (s < 0 || e > n || e - s < 2) continue;
          lineB.addPolyline(&px[s], &py[s], &pz[s], (E_Int)(e-s), isPolygon);
        }
        break;
      }

      case 31: // MultiPatch (always has Z)
      {
        if (clen < 44) { ok = false; break; }
        int64_t np = i32le(r+36), n = i32le(r+40);
        if (np < 0 || n < 0 || clen < 44 + 8*np + 16*n + 16 + 8*n) { ok = false; break; }
        const unsigned char* parts = r + 44;
        const unsigned char* ptype = r + 44 + 4*np;
        const unsigned char* xy = r + 44 + 8*np;
        decodePoints(xy, xy+16*n+16, n, px, py, pz);
        for (int64_t p = 0; p < np; p++)
        {
          int64_t s = i32le(parts + 4*p);
          int64_t e = (p+1 < np) ? i32le(parts + 4*(p+1)) : n;
          int32_t t = i32le(ptype + 4*p);
          if (s < 0 || e > n || e - s < 3) continue;
          if (t == 0 || t == 1) // 0: triangle strip, 1: triangle fan
          {
            E_Int base = (E_Int)triB.x.size(); // new vertex j has index base+j+1
            E_Int m = (E_Int)(e - s);
            for (int64_t i = s; i < e; i++) triB.addPoint(px[i], py[i], pz[i]);
            if (t == 0)
            {
              for (E_Int i = 0; i < m-2; i++)
              {
                if (i % 2 == 0) triB.addTri(base+i+1, base+i+2, base+i+3);
                else triB.addTri(base+i+2, base+i+1, base+i+3);
              }
            }
            else
            {
              for (E_Int i = 1; i < m-1; i++)
                triB.addTri(base+1, base+i+1, base+i+2);
            }
          }
          else if (!warnedRing)
          {
            printf("Warning: shpread: multipatch ring parts are not supported "
                   "(skipped).\n");
            warnedRing = true;
          }
        }
        break;
      }

      default:
        nUnsupported++;
        break;
    }
    if (!ok) nBad++;

    if (!SHP_MERGE_RECORDS) // one zone per record
    {
      snprintf(name, sizeof(name), "Record_" SF_D_, recNum);
      if (!lineB.empty())
      {
        pushUnstructured(lineB, name, unstructField, connectivity, eltType, unsNames);
        lineB.clear();
      }
      if (!triB.empty())
      {
        pushUnstructured(triB, name, unstructField, connectivity, eltType, unsNames);
        triB.clear();
      }
    }
  }

  // Remaining merged geometry (only if SHP_MERGE_RECORDS)
  if (!lineB.empty())
    pushUnstructured(lineB, "Shapefile", unstructField, connectivity, eltType, unsNames);
  if (!triB.empty())
    pushUnstructured(triB, "Shapefile", unstructField, connectivity, eltType, unsNames);

  // zone names: structured zones first, then unstructured zones
  if (!ptsB.empty())
    pushStructured(ptsB, "Points", structField, ni, nj, nk, zoneNames);
  for (size_t i = 0; i < unsNames.size(); i++) zoneNames.push_back(unsNames[i]);

  if (nBad > 0)
    printf("Warning: shpread: " SF_D_ " malformed record(s) skipped.\n", nBad);
  if (nUnsupported > 0)
    printf("Warning: shpread: " SF_D_ " record(s) of unsupported type skipped.\n",
           nUnsupported);
  if (structField.empty() && unstructField.empty())
    printf("Warning: shpread: no geometry found in %s (" SF_D_ " null shape(s)).\n",
           file, nNull);

  varString = new char[8];
  strcpy(varString, "x,y,z");
  return 0;
}

//=============================================================================
// i2s / i3s helpers
//=============================================================================
namespace
{
// Next meaningful line: skips blank lines, '#' comments and ':' keyword lines
// (header). A ":FileType" line is checked to contain i2s or i3s.
bool nextI2SLine(ifstream& in, string& line, size_t& lineNo, bool& fileTypeOK)
{
  while (getline(in, line))
  {
    lineNo++;
    if (lineNo == 1 && line.size() >= 3 && (unsigned char)line[0] == 0xEF &&
        (unsigned char)line[1] == 0xBB && (unsigned char)line[2] == 0xBF)
      line.erase(0, 3); // UTF-8 BOM
    size_t a = line.find_first_not_of(" \t\r\n");
    if (a == string::npos) continue;
    if (line[a] == '#') continue;
    if (line[a] == ':')
    {
      string low = line.substr(a);
      for (size_t i = 0; i < low.size(); i++)
        if (low[i] >= 'A' && low[i] <= 'Z') low[i] = (char)(low[i] - 'A' + 'a');
      if (low.compare(0, 9, ":filetype") == 0 &&
          low.find("i2s") == string::npos && low.find("i3s") == string::npos)
        fileTypeOK = false;
      continue;
    }
    line.erase(0, a);
    return true;
  }
  return false;
}

int parseDoubles(const char* s, double* v, int nmax)
{
  int n = 0; char* end;
  while (n < nmax)
  {
    while (*s == ' ' || *s == '\t' || *s == ',' || *s == '\r') s++;
    double d = strtod(s, &end);
    if (end == s) break;
    v[n++] = d; s = end;
  }
  return n;
}

void freeUnstructured(vector<FldArrayF*>& uf, vector<FldArrayI*>& cn,
                      vector<E_Int>& et, vector<char*>& names)
{
  for (size_t i = 0; i < uf.size(); i++) delete uf[i];
  for (size_t i = 0; i < cn.size(); i++) delete cn[i];
  for (size_t i = 0; i < names.size(); i++) delete [] names[i];
  uf.clear(); cn.clear(); et.clear(); names.clear();
}

} // anonymous namespace

//=============================================================================
/* i2sread: BlueKenue / Telemac ascii polyline set (.i2s, .i3s) reader.
   Layout: header lines (starting with '#' or ':', ending with :EndHeader),
   then for each polyline a line "npts [attribute values...]" followed by
   npts lines "x y [z]". A polyline whose last point equals the first one is
   a closed polygon. Each polyline gives one BAR zone.
   Return 0 if ok, 1 if failed. */
//=============================================================================
E_Int K_IO::GenIO::i2sread(
  char* file, char*& varString,
  vector<FldArrayF*>& structField,
  vector<E_Int>& ni, vector<E_Int>& nj, vector<E_Int>& nk,
  vector<FldArrayF*>& unstructField,
  vector<FldArrayI*>& connectivity,
  vector<E_Int>& eltType, vector<char*>& zoneNames)
{
  ifstream in(file);
  if (!in)
  {
    printf("Warning: i2sread: cannot open file %s.\n", file);
    return 1;
  }

  string line;
  size_t lineNo = 0;
  bool fileTypeOK = true;
  vector<char*> names;
  vector<E_Float> px, py, pz;
  E_Int nLines = 0, nSkipped = 0;
  char name[64];

  while (nextI2SLine(in, line, lineNo, fileTypeOK))
  {
    // Polyline header: number of points, then optional attribute values
    char* end;
    long n = strtol(line.c_str(), &end, 10);
    if (end == line.c_str() || n < 0 ||
        (*end != '\0' && *end != ' ' && *end != '\t' && *end != '\r'))
    {
      printf("Warning: i2sread: line " SF_D_ ": polyline header expected "
             "(number of points).\n", (E_Int)lineNo);
      freeUnstructured(unstructField, connectivity, eltType, names);
      return 1;
    }

    px.clear(); py.clear(); pz.clear();
    bool complete = true;
    for (long i = 0; i < n; i++)
    {
      if (!nextI2SLine(in, line, lineNo, fileTypeOK)) { complete = false; break; }
      double v[3];
      int nv = parseDoubles(line.c_str(), v, 3);
      if (nv < 2)
      {
        printf("Warning: i2sread: line " SF_D_ ": x y [z] expected.\n",
               (E_Int)lineNo);
        freeUnstructured(unstructField, connectivity, eltType, names);
        return 1;
      }
      px.push_back(v[0]); py.push_back(v[1]); pz.push_back(nv > 2 ? v[2] : 0.);
    }
    if (!complete)
    {
      printf("Warning: i2sread: file ends in the middle of a polyline "
             "(last one dropped).\n");
      break;
    }
    if (n < 2) { nSkipped++; continue; }

    bool closed = (px.front() == px.back() && py.front() == py.back() &&
                   pz.front() == pz.back());
    ZoneBuilder zb(2);
    zb.addPolyline(&px[0], &py[0], &pz[0], (E_Int)n, closed);
    if (zb.empty()) { nSkipped++; continue; }
    nLines++;
    snprintf(name, sizeof(name), "Polyline_" SF_D_, nLines);
    pushUnstructured(zb, name, unstructField, connectivity, eltType, names);
  }

  if (!fileTypeOK)
    printf("Warning: i2sread: %s: :FileType is neither i2s nor i3s.\n", file);
  if (nSkipped > 0)
    printf("Warning: i2sread: " SF_D_ " degenerate polyline(s) skipped.\n", nSkipped);
  if (nLines == 0)
  {
    printf("Warning: i2sread: no polyline found in %s.\n", file);
    freeUnstructured(unstructField, connectivity, eltType, names);
    return 1;
  }

  for (size_t i = 0; i < names.size(); i++) zoneNames.push_back(names[i]);
  varString = new char[8];
  strcpy(varString, "x,y,z");
  return 0;
}
