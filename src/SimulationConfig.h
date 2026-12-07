#pragma once
#include <cstdint>
#include <cmath>
#include <common/Vec2.h>

constexpr int MENUSIZE = 40;
constexpr int BARSIZE  = 17;

constexpr float M_GRAV = 6.67300e-1f;

//CELL, the size of the pressure, gravity, and wall maps. Larger than 1 to prevent extreme lag
constexpr int CELL = 4;
constexpr Vec2<int> CELLS = Vec2(153, 96);
constexpr Vec2<int> RES = CELLS * CELL;

constexpr int XCELLS = CELLS.X;
constexpr int YCELLS = CELLS.Y;
constexpr int NCELL  = XCELLS * YCELLS;
constexpr int XRES   = RES.X;
constexpr int YRES   = RES.Y;
constexpr int NPART  = XRES * YRES;

constexpr int XCNTR = XRES / 2;
constexpr int YCNTR = YRES / 2;

constexpr Vec2<int> WINDOW = RES + Vec2(BARSIZE, MENUSIZE);

constexpr int WINDOWW = WINDOW.X;
constexpr int WINDOWH = WINDOW.Y;

// Air (pressure, air velocity and ambient heat) runs on a finer grid than walls and gravity. Walls, gravity and the save format
// stay on CELL-sized blocks; each block holds AIRSCALE x AIRSCALE air cells.
constexpr int AIRCELL = 2;
static_assert(CELL % AIRCELL == 0, "CELL must be a multiple of AIRCELL");
constexpr int AIRSCALE = CELL / AIRCELL;                 // air cells per block, along each axis
constexpr int AIRAREA  = AIRSCALE * AIRSCALE;            // air cells per block
constexpr Vec2<int> AIRCELLS = CELLS * AIRSCALE;
constexpr int AXCELLS  = AIRCELLS.X;
constexpr int AYCELLS  = AIRCELLS.Y;
constexpr int NAIRCELL = AXCELLS * AYCELLS;
// The air solver can move a wave at most one air cell per step, so it takes AIRSCALE steps per frame to keep waves travelling as
// many pixels per frame as they did on the old 4x4 grid.
constexpr int AIRSUBSTEPS = AIRSCALE;
// An air cell is 1/AIRAREA of a block and holds 1/AIRAREA as many particles, so a particle's effect on its air cell is applied as if
// AIRAREA times: that keeps explosions, black holes, drag and so on as strong per area as they were on the old 4x4 grid.
constexpr float AirAdd(float amount) { return amount * AIRAREA; }          // for "add this much pressure/velocity/heat"
inline float AirRelax(float rate) { return 1.0f - std::pow(1.0f - rate, float(AIRAREA)); }   // for "move a fraction 'rate' toward a target"

constexpr int MAXSIGNS = 16;

constexpr int   ISTP            = CELL / 2;
constexpr float CFDS            = 4.0f / CELL;
constexpr float MAX_VELOCITY = 1e4f;

//Air constants
constexpr float AIR_TSTEPP = 0.3f;
constexpr float AIR_TSTEPV = 0.4f;
constexpr float AIR_VADV   = 0.3f;
constexpr float AIR_VLOSS  = 0.999f;
constexpr float AIR_PLOSS  = 0.9999f;

constexpr int NGOL = 24;

enum DefaultBrushes
{
	BRUSH_CIRCLE,
	BRUSH_SQUARE,
	BRUSH_TRIANGLE,
	NUM_DEFAULTBRUSHES,
};

//Photon constants
constexpr int SURF_RANGE     = 10;
constexpr int NORMAL_MIN_EST =  3;
constexpr int NORMAL_INTERP  = 20;
constexpr int NORMAL_FRAC    = 16;

constexpr auto REFRACT = UINT32_C(0x80000000);

/* heavy flint glass, for awesome refraction/dispersion
   this way you can make roof prisms easily */
constexpr float GLASS_IOR  = 1.9f;
constexpr float GLASS_DISP = 0.07f;

constexpr float R_TEMP = 22;
