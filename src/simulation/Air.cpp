#include "Air.h"
#include "Simulation.h"
#include "ElementClasses.h"
#include "common/tpt-rand.h"
#include <cmath>
#include <algorithm>

// The air runs AIRSUBSTEPS steps per frame (see SimulationConfig.h). Per-frame losses are split evenly between the steps.
static const float airPLossStep = std::pow(AIR_PLOSS, 1.0f / AIRSUBSTEPS);
static const float airVLossStep = std::pow(AIR_VLOSS, 1.0f / AIRSUBSTEPS);
static const float edgeMixPStep = std::pow(0.8f, 1.0f / AIRSUBSTEPS);
static const float edgeMixVStep = std::pow(0.9f, 1.0f / AIRSUBSTEPS);
// advection mixes in a fraction AIR_VADV per frame
static const float airVAdvStep = 1.0f - std::pow(1.0f - AIR_VADV, 1.0f / AIRSUBSTEPS);

void Air::make_kernel(void) //used for velocity
{
	float s = 0.0f;
	for (auto j=-1; j<2; j++)
	{
		for (auto i=-1; i<2; i++)
		{
			// blur per step, widened so that AIRSUBSTEPS steps on AIRCELL cells spread as far (in pixels) per frame as one step did on CELL cells
			kernel[(i+1)+3*(j+1)] = expf(-2.0f*AIRSUBSTEPS/float(AIRSCALE*AIRSCALE)*(i*i+j*j));
			s += kernel[(i+1)+3*(j+1)];
		}
	}
	s = 1.0f / s;
	for (auto j=-1; j<2; j++)
	{
		for (auto i=-1; i<2; i++)
		{
			kernel[(i+1)+3*(j+1)] *= s;
		}
	}
}

// Version of vorticity used for rendering
float Air::vorticity(const RenderableSimulation & sm, int y, int x)
{
	auto &vx = sm.vx;
	auto &vy = sm.vy;

	if (x > 1 && x < AXCELLS-2 && y > 1 && y < AYCELLS-2)
	{
		// dvy/dx - dvx/dy
		auto dvydx = vy[y][x+1] - vy[y][x-1];
		auto dvxdy = vx[y+1][x] - vx[y-1][x];
		return (dvydx - dvxdy)*0.5f;
	}
	else
		return 0.0f;
}

// Version of vorticity which takes bmap_blockair into account
float vorticityBmap(const Simulation & sm, int y, int x)
{
	auto &vx = sm.vx;
	auto &vy = sm.vy;
	auto &bmap = sm.air->bmap_blockair;

	if (x > 1 && x < AXCELLS-2 && y > 1 && y < AYCELLS-2)
	{
		// dvy/dx - dvx/dy
		auto dvydx = (bmap[y][x] || bmap[y][x+1] || bmap[y][x-1]) ? 0.0f : vy[y][x+1] - vy[y][x-1];
		auto dvxdy = (bmap[y][x] || bmap[y+1][x] || bmap[y-1][x]) ? 0.0f : vx[y+1][x] - vx[y-1][x];
		return (dvydx - dvxdy)*0.5f;
	}
	else
		return 0.0f;
}

void Air::Clear()
{
	std::fill(&sim.pv[0][0], &sim.pv[0][0]+NAIRCELL, edgePressure);
	std::fill(&sim.vx[0][0], &sim.vx[0][0]+NAIRCELL, edgeVelocityX);
	std::fill(&sim.vy[0][0], &sim.vy[0][0]+NAIRCELL, edgeVelocityY);
}

void Air::ClearAirH()
{
	std::fill(&sim.hv[0][0], &sim.hv[0][0]+NAIRCELL, ambientAirTemp);
}

// Used when updating temp or velocity from far away
const float advDistanceMult = 0.7f;

void Air::update_airh(void)
{
	for (auto sub = 0; sub < AIRSUBSTEPS; sub++)
	{
		update_airh_step();
	}
}

void Air::update_airh_step(void)
{
	auto &vx = sim.vx;
	auto &vy = sim.vy;
	auto &hv = sim.hv;
	for (auto i=0; i<AYCELLS; i++) //sets air temp on the edges every frame
	{
		hv[i][0] = ambientAirTemp;
		hv[i][1] = ambientAirTemp;
		hv[i][AXCELLS-2] = ambientAirTemp;
		hv[i][AXCELLS-1] = ambientAirTemp;
	}
	for (auto i=0; i<AXCELLS; i++) //sets air temp on the edges every frame
	{
		hv[0][i] = ambientAirTemp;
		hv[1][i] = ambientAirTemp;
		hv[AYCELLS-2][i] = ambientAirTemp;
		hv[AYCELLS-1][i] = ambientAirTemp;
	}
	for (auto y=0; y<AYCELLS; y++) //update air temp and velocity
	{
		for (auto x=0; x<AXCELLS; x++)
		{
			auto dh = 0.0f;
			auto dx = 0.0f;
			auto dy = 0.0f;
			for (auto j = -1; j <= 1; j++)
			{
				for (auto i = -1; i <= 1; i++)
				{
					if (y+j > 0 && y+j < AYCELLS-1 && x+i > 0 && x+i < AXCELLS-1 && !(bmap_blockairh[y+j][x+i]&0x8))
					{
						auto f = kernel[i+1+(j+1)*3];
						dh += hv[y+j][x+i]*f;
						dx += vx[y+j][x+i]*f;
						dy += vy[y+j][x+i]*f;
					}
					else
					{
						auto f = kernel[i+1+(j+1)*3];
						dh += hv[y][x]*f;
						dx += vx[y][x]*f;
						dy += vy[y][x]*f;
					}
				}
			}

			// Trying to take air temp from far away.
			// The code is almost identical to the "far away" velocity code from update_air
			auto tx = x - dx*advDistanceMult;
			auto ty = y - dy*advDistanceMult;
			if ((std::abs(dx*advDistanceMult)>1.0f || std::abs(dy*advDistanceMult)>1.0f) && (tx>=2 && tx<AXCELLS-2 && ty>=2 && ty<AYCELLS-2))
			{
				float stepX, stepY;
				int stepLimit;
				if (std::abs(dx)>std::abs(dy))
				{
					stepX = (dx<0.0f) ? 1.f : -1.f;
					stepY = -dy/fabsf(dx);
					stepLimit = (int)(fabsf(dx*advDistanceMult));
				}
				else
				{
					stepY = (dy<0.0f) ? 1.f : -1.f;
					stepX = -dx/fabsf(dy);
					stepLimit = (int)(fabsf(dy*advDistanceMult));
				}
				tx = float(x);
				ty = float(y);
				auto step = 0;
				for (; step<stepLimit; ++step)
				{
					tx += stepX;
					ty += stepY;
					if (!InAirBounds(int(tx+0.5f), int(ty+0.5f)) || bmap_blockairh[(int)(ty+0.5f)][(int)(tx+0.5f)]&0x8)
					{
						tx -= stepX;
						ty -= stepY;
						break;
					}
				}
				if (step==stepLimit)
				{
					// No wall found
					tx = x - dx*advDistanceMult;
					ty = y - dy*advDistanceMult;
				}
			}
			auto i = (int)tx;
			auto j = (int)ty;
			tx -= i;
			ty -= j;
			if (!(bmap_blockairh[y][x]&0x8) && i>=0 && i<AXCELLS-1 && j>=0 && j<AYCELLS-1 && tx >= 0.0f && ty >= 0.0f)
			{
				auto odh = dh;
				dh *= 1.0f - airVAdvStep;
				dh += airVAdvStep*(1.0f-tx)*(1.0f-ty)*((bmap_blockairh[j][i]&0x8) ? odh : hv[j][i]);
				dh += airVAdvStep*tx*(1.0f-ty)*((bmap_blockairh[j][i+1]&0x8) ? odh : hv[j][i+1]);
				dh += airVAdvStep*(1.0f-tx)*ty*((bmap_blockairh[j+1][i]&0x8) ? odh : hv[j+1][i]);
				dh += airVAdvStep*tx*ty*((bmap_blockairh[j+1][i+1]&0x8) ? odh : hv[j+1][i+1]);
			}

			// Don't update if the current cell blocks ambient heat
			if (bmap_blockairh[y][x]&0x8)
				dh = hv[y][x];

			// Temp caps
			if (dh > MAX_TEMP) dh = MAX_TEMP;
			if (dh < MIN_TEMP) dh = MIN_TEMP;

			ohv[y][x] = dh;

			// Air convection.
			float dvx, dvy;
			dvx = vx[y][x];
		       	dvy = vy[y][x];

			if (x>=2 && x<AXCELLS-2 && y>=2 && y<AYCELLS-2)
			{
				float convGravX, convGravY;
				sim.GetGravityField(x*AIRCELL, y*AIRCELL, -1.0f, -1.0f, convGravX, convGravY);
				convGravX /= AIRSUBSTEPS; // the convection impulse is shared between the steps of a frame
				convGravY /= AIRSUBSTEPS;

				switch (convectionMode)
				{
					case AIRC_LEGACY:
						{
							// Air convection pre 99.0
							auto weight = ((hv[y][x] - hv[y][x-1]) * convGravX + (hv[y][x] - hv[y-1][x]) * convGravY) / 5000.0f;
							if (weight > 0 && !(bmap_blockairh[y-1][x]&0x8))
							{
								dvx += weight * convGravX;
								dvy += weight * convGravY;
							}
						}
						break;
					case AIRC_BOUSSINESQ:
						{
							// Boussinesq approximation, i.e. we assume density to be nonconstant only
							// near the gravity term of the fluid equation, and we suppose that it depends linearly on the
							// difference between the current temperature (hv[y][x]) and some "stationary" temperature (ambientAirTemp).

							// Cap the gravity field
							float gravMagn = std::sqrt(convGravX*convGravX + convGravY*convGravY);
							if (gravMagn > 10.0f)
							{
								convGravX /= 0.1f*gravMagn;
								convGravY /= 0.1f*gravMagn;
							}

							auto weight = (hv[y][x] - ambientAirTemp) / 10000.0f;

							// Our approximation works best when the temperature difference is small, so we cap it from above.
							if (weight > 0.01f) weight = 0.01f;

							dvx += weight * convGravX;
							dvy += weight * convGravY;
						}
						break;
					default:
						break;
				}
			}

			// Velocity cap
			if (dvx > MAX_PRESSURE) dvx = MAX_PRESSURE;
			if (dvx < MIN_PRESSURE) dvx = MIN_PRESSURE;
			if (dvy > MAX_PRESSURE) dvy = MAX_PRESSURE;
			if (dvy < MIN_PRESSURE) dvy = MIN_PRESSURE;

			vx[y][x] = dvx;
			vy[y][x] = dvy;
		}
	}
	memcpy(hv, ohv, sizeof(hv));
}

static float Mix(float a, float b, float f)
{
	return a + (b - a) * f;
}

void Air::update_air(void)
{
	for (auto sub = 0; sub < AIRSUBSTEPS; sub++)
	{
		update_air_step();
	}
}

void Air::update_air_step(void)
{
	auto &vx = sim.vx;
	auto &vy = sim.vy;
	auto &pv = sim.pv;
	auto &fvx = sim.fvx;
	auto &fvy = sim.fvy;
	auto &bmap = sim.bmap;
	if (airMode != AIR_NOUPDATE) //airMode 4 is no air/pressure update
	{
		for (auto i=0; i<AYCELLS; i++) //reduces pressure/velocity on the edges every frame
		{
			pv[i][       0] = Mix(edgePressure , pv[i][       0], edgeMixPStep);
			pv[i][       1] = Mix(edgePressure , pv[i][       1], edgeMixPStep);
			pv[i][AXCELLS-2] = Mix(edgePressure , pv[i][AXCELLS-2], edgeMixPStep);
			pv[i][AXCELLS-1] = Mix(edgePressure , pv[i][AXCELLS-1], edgeMixPStep);
			vx[i][       0] = Mix(edgeVelocityX, vx[i][       0], edgeMixVStep);
			vx[i][       1] = Mix(edgeVelocityX, vx[i][       1], edgeMixVStep);
			vx[i][AXCELLS-2] = Mix(edgeVelocityX, vx[i][AXCELLS-2], edgeMixVStep);
			vx[i][AXCELLS-1] = Mix(edgeVelocityX, vx[i][AXCELLS-1], edgeMixVStep);
			vy[i][       0] = Mix(edgeVelocityY, vy[i][       0], edgeMixVStep);
			vy[i][       1] = Mix(edgeVelocityY, vy[i][       1], edgeMixVStep);
			vy[i][AXCELLS-2] = Mix(edgeVelocityY, vy[i][AXCELLS-2], edgeMixVStep);
			vy[i][AXCELLS-1] = Mix(edgeVelocityY, vy[i][AXCELLS-1], edgeMixVStep);
		}
		for (auto i=0; i<AXCELLS; i++) //reduces pressure/velocity on the edges every frame
		{
			pv[       0][i] = Mix(edgePressure , pv[       0][i], edgeMixPStep);
			pv[       1][i] = Mix(edgePressure , pv[       1][i], edgeMixPStep);
			pv[AYCELLS-2][i] = Mix(edgePressure , pv[AYCELLS-2][i], edgeMixPStep);
			pv[AYCELLS-1][i] = Mix(edgePressure , pv[AYCELLS-1][i], edgeMixPStep);
			vx[       0][i] = Mix(edgeVelocityX, vx[       0][i], edgeMixVStep);
			vx[       1][i] = Mix(edgeVelocityX, vx[       1][i], edgeMixVStep);
			vx[AYCELLS-2][i] = Mix(edgeVelocityX, vx[AYCELLS-2][i], edgeMixVStep);
			vx[AYCELLS-1][i] = Mix(edgeVelocityX, vx[AYCELLS-1][i], edgeMixVStep);
			vy[       0][i] = Mix(edgeVelocityY, vy[       0][i], edgeMixVStep);
			vy[       1][i] = Mix(edgeVelocityY, vy[       1][i], edgeMixVStep);
			vy[AYCELLS-2][i] = Mix(edgeVelocityY, vy[AYCELLS-2][i], edgeMixVStep);
			vy[AYCELLS-1][i] = Mix(edgeVelocityY, vy[AYCELLS-1][i], edgeMixVStep);
		}

		for (auto j=1; j<AYCELLS-1; j++) //clear some velocities near walls
		{
			for (auto i=1; i<AXCELLS-1; i++)
			{
				if (bmap_blockair[j][i])
				{
					vx[j][i] = 0.0f;
					vx[j][i-1] = 0.0f;
					vx[j][i+1] = 0.0f;
					vy[j][i] = 0.0f;
					vy[j-1][i] = 0.0f;
					vy[j+1][i] = 0.0f;
				}
			}
		}

		for (auto y=1; y<AYCELLS-1; y++) //pressure adjustments from velocity
		{
			for (auto x=1; x<AXCELLS-1; x++)
			{
				auto dp = 0.0f;
				dp += vx[y][x-1] - vx[y][x+1];
				dp += vy[y-1][x] - vy[y+1][x];
				pv[y][x] = Mix(edgePressure, pv[y][x], airPLossStep);
				pv[y][x] += dp*AIR_TSTEPP * 0.5f;;
			}
		}

		for (auto y=1; y<AYCELLS-1; y++) //velocity adjustments from pressure
		{
			for (auto x=1; x<AXCELLS-1; x++)
			{
				auto dx = 0.0f;
				auto dy = 0.0f;
				dx += pv[y][x-1] - pv[y][x+1];
				dy += pv[y-1][x] - pv[y+1][x];
				vx[y][x] = Mix(edgeVelocityX, vx[y][x], airVLossStep);
				vy[y][x] = Mix(edgeVelocityY, vy[y][x], airVLossStep);
				vx[y][x] += dx*AIR_TSTEPV * 0.5f;
				vy[y][x] += dy*AIR_TSTEPV * 0.5f;
				if (bmap_blockair[y][x-1] || bmap_blockair[y][x] || bmap_blockair[y][x+1])
					vx[y][x] = 0;
				if (bmap_blockair[y-1][x] || bmap_blockair[y][x] || bmap_blockair[y+1][x])
					vy[y][x] = 0;
			}
		}

		for (auto y=0; y<AYCELLS; y++) //update velocity and pressure
		{
			for (auto x=0; x<AXCELLS; x++)
			{
				auto dx = 0.0f;
				auto dy = 0.0f;
				auto dp = 0.0f;
				for (auto j=-1; j<2; j++)
				{
					for (auto i=-1; i<2; i++)
					{
						if (y+j>0 && y+j<AYCELLS-1 &&
						        x+i>0 && x+i<AXCELLS-1 &&
						        !bmap_blockair[y+j][x+i])
						{
							auto f = kernel[i+1+(j+1)*3];
							dx += vx[y+j][x+i]*f;
							dy += vy[y+j][x+i]*f;
							dp += pv[y+j][x+i]*f;
						}
						else
						{
							auto f = kernel[i+1+(j+1)*3];
							dx += vx[y][x]*f;
							dy += vy[y][x]*f;
							dp += pv[y][x]*f;
						}
					}
				}

				auto tx = x - dx*advDistanceMult;
				auto ty = y - dy*advDistanceMult;
				if ((std::abs(dx*advDistanceMult)>1.0f || std::abs(dy*advDistanceMult)>1.0f) && (tx>=2 && tx<AXCELLS-2 && ty>=2 && ty<AYCELLS-2))
				{
					// Trying to take velocity from far away, check whether there is an intervening wall.
					// Step from current position to desired source location, looking for walls, with either the x or y step size being 1 cell
					float stepX, stepY;
					int stepLimit;
					if (std::abs(dx)>std::abs(dy))
					{
						stepX = (dx<0.0f) ? 1.f : -1.f;
						stepY = -dy/fabsf(dx);
						stepLimit = (int)(fabsf(dx*advDistanceMult));
					}
					else
					{
						stepY = (dy<0.0f) ? 1.f : -1.f;
						stepX = -dx/fabsf(dy);
						stepLimit = (int)(fabsf(dy*advDistanceMult));
					}
					tx = float(x);
					ty = float(y);
					auto step = 0;
					for (; step<stepLimit; ++step)
					{
						tx += stepX;
						ty += stepY;
						if (!InAirBounds(int(tx+0.5f), int(ty+0.5f)) || bmap_blockair[(int)(ty+0.5f)][(int)(tx+0.5f)])
						{
							tx -= stepX;
							ty -= stepY;
							break;
						}
					}
					if (step==stepLimit)
					{
						// No wall found
						tx = x - dx*advDistanceMult;
						ty = y - dy*advDistanceMult;
					}
				}
				auto i = (int)tx;
				auto j = (int)ty;
				tx -= i;
				ty -= j;
				if (!bmap_blockair[y][x] && i>=2 && i<AXCELLS-3 && j>=2 && j<AYCELLS-3 && tx >= 0.0f && ty >= 0.0f)
				{
					dx *= 1.0f - airVAdvStep;
					dy *= 1.0f - airVAdvStep;

					dx += airVAdvStep*(1.0f-tx)*(1.0f-ty)*vx[j][i];
					dy += airVAdvStep*(1.0f-tx)*(1.0f-ty)*vy[j][i];

					dx += airVAdvStep*tx*(1.0f-ty)*vx[j][i+1];
					dy += airVAdvStep*tx*(1.0f-ty)*vy[j][i+1];

					dx += airVAdvStep*(1.0f-tx)*ty*vx[j+1][i];
					dy += airVAdvStep*(1.0f-tx)*ty*vy[j+1][i];

					dx += airVAdvStep*tx*ty*vx[j+1][i+1];
					dy += airVAdvStep*tx*ty*vy[j+1][i+1];
				}

				//Vorticity confinement
				if (vorticityCoeff > 0.0f && x > 1 && x < AXCELLS-2 && y > 1 && y < AYCELLS-2)
				{
					auto dwx = (std::abs(vorticityBmap(sim, y, x+1)) - std::abs(vorticityBmap(sim, y, x-1)))*0.5f;
					auto dwy = (std::abs(vorticityBmap(sim, y+1, x)) - std::abs(vorticityBmap(sim, y-1, x)))*0.5f;
					auto norm = std::hypot(dwx, dwy);
					auto w = vorticityBmap(sim, y, x);

					dx += vorticityCoeff/5.0f/AIRSUBSTEPS * dwy / (norm + 0.001f) * w; // shared between the steps of a frame
					dy += vorticityCoeff/5.0f/AIRSUBSTEPS * (-dwx) / (norm + 0.001f) * w;
				}

				if (bmap[y/AIRSCALE][x/AIRSCALE] == WL_FAN) // fans are walls, so they live on the block map
				{
					dx += fvx[y/AIRSCALE][x/AIRSCALE] / AIRSUBSTEPS; // shared between the steps of a frame
					dy += fvy[y/AIRSCALE][x/AIRSCALE] / AIRSUBSTEPS;
				}
				// pressure/velocity caps
				if (dp > MAX_PRESSURE) dp = MAX_PRESSURE;
				if (dp < MIN_PRESSURE) dp = MIN_PRESSURE;
				if (dx > MAX_PRESSURE) dx = MAX_PRESSURE;
				if (dx < MIN_PRESSURE) dx = MIN_PRESSURE;
				if (dy > MAX_PRESSURE) dy = MAX_PRESSURE;
				if (dy < MIN_PRESSURE) dy = MIN_PRESSURE;


				switch (airMode)
				{
				default:
				case AIR_ON:  //Default
					break;
				case AIR_PRESSUREOFF:  //0 Pressure
					dp = 0.0f;
					break;
				case AIR_VELOCITYOFF:  //0 Velocity
					dx = 0.0f;
					dy = 0.0f;
					break;
				case AIR_OFF: //0 Air
					dx = 0.0f;
					dy = 0.0f;
					dp = 0.0f;
					break;
				case AIR_NOUPDATE: //No Update
					break;
				}

				ovx[y][x] = dx;
				ovy[y][x] = dy;
				opv[y][x] = dp;
			}
		}
		memcpy(vx, ovx, sizeof(vx));
		memcpy(vy, ovy, sizeof(vy));
		memcpy(pv, opv, sizeof(pv));
	}
}

void Air::Invert()
{
	auto &vx = sim.vx;
	auto &vy = sim.vy;
	auto &pv = sim.pv;
	for (auto nx = 0; nx<AXCELLS; nx++)
	{
		for (auto ny = 0; ny<AYCELLS; ny++)
		{
			pv[ny][nx] = -pv[ny][nx];
			vx[ny][nx] = -vx[ny][nx];
			vy[ny][nx] = -vy[ny][nx];
		}
	}
}

// called when loading saves / stamps to ensure nothing "leaks" the first frame
void Air::ApproximateBlockAirMaps(Rect<int> targetBlocks)
{
	// targetBlocks is in blocks (CELL units); every block covers AIRSCALE x AIRSCALE air cells
	for (auto [ x, y ] : targetBlocks)
	{
		auto blockair = (sim.bmap[y][x]==WL_WALL || sim.bmap[y][x]==WL_WALLELEC || sim.bmap[y][x]==WL_BLOCKAIR || (sim.bmap[y][x]==WL_EWALL && !sim.emap[y][x]));
		auto blockairh = (blockair || sim.bmap[y][x]==WL_GRAV) ? 0x8 : 0;
		for (auto sy = 0; sy < AIRSCALE; sy++)
		{
			for (auto sx = 0; sx < AIRSCALE; sx++)
			{
				bmap_blockair [y*AIRSCALE+sy][x*AIRSCALE+sx] = blockair;
				bmap_blockairh[y*AIRSCALE+sy][x*AIRSCALE+sx] = blockairh;
			}
		}
	}

	auto &sd = SimulationData::CRef();
	auto &elements = sd.elements;
	for (int i = 0; i < sim.parts.active; i++)
	{
		int type = sim.parts[i].type;
		if (!type)
			continue;
		int px = (int)(sim.parts[i].x+0.5f), py = (int)(sim.parts[i].y+0.5f);
		if (!targetBlocks.Contains({ px/CELL, py/CELL }))
			continue;
		int x = px/AIRCELL, y = py/AIRCELL;
		// Real TTAN would only block if there was enough TTAN
		// but it would be more expensive and complicated to actually check that
		// so just block for a frame, if it wasn't supposed to block it will continue allowing air next frame
		if (type == PT_TTAN || type == PT_RSSS)
		{
			bmap_blockair[y][x] = 1;
			bmap_blockairh[y][x] = 0x8;
		}
		// mostly accurate insulator blocking, besides checking GEL
		else if (sd.IsHeatInsulator(sim.parts[i]) || elements[type].HeatConduct <= (sim.rng()%250))
		{
			if (!(bmap_blockairh[y][x]&0x8))
				bmap_blockairh[y][x] = std::min(bmap_blockairh[y][x] + AIRAREA, 0x8); // half of the cell's pixels insulating blocks it, as on the old 4x4 grid
		}
	}
}

Air::Air(Simulation & simulation):
	sim(simulation),
	airMode(AIR_ON),
	ambientAirTemp(R_TEMP + 273.15f),
	edgePressure(0),
	edgeVelocityX(0),
	edgeVelocityY(0),
	vorticityCoeff(0.1f),
	convectionMode(AIRC_BOUSSINESQ)
{
	//Simulation should do this.
	make_kernel();
	std::fill(&bmap_blockair [0][0], &bmap_blockair [0][0] + NAIRCELL, 0);
	std::fill(&bmap_blockairh[0][0], &bmap_blockairh[0][0] + NAIRCELL, 0);
	std::fill(&sim.vx[0][0], &sim.vx[0][0] + NAIRCELL, 0.0f);
	std::fill(&ovx   [0][0], &ovx   [0][0] + NAIRCELL, 0.0f);
	std::fill(&sim.vy[0][0], &sim.vy[0][0] + NAIRCELL, 0.0f);
	std::fill(&ovy   [0][0], &ovy   [0][0] + NAIRCELL, 0.0f);
	std::fill(&sim.hv[0][0], &sim.hv[0][0] + NAIRCELL, 0.0f);
	std::fill(&ohv   [0][0], &ohv   [0][0] + NAIRCELL, 0.0f);
	std::fill(&sim.pv[0][0], &sim.pv[0][0] + NAIRCELL, 0.0f);
	std::fill(&opv   [0][0], &opv   [0][0] + NAIRCELL, 0.0f);
}
