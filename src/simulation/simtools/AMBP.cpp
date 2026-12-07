#include "simulation/ToolCommon.h"

static int perform(SimTool *tool, Simulation * sim, Particle * cpart, int x, int y, int brushX, int brushY, float strength);

void SimTool::Tool_AMBP()
{
	Identifier = "DEFAULT_TOOL_AMBP";
	Name = "AMBP";
	Colour = 0xFFDD00_rgb;
	Description = "Increases ambient air temperature.";
	Perform = &perform;
}

static int perform(SimTool *tool, Simulation *sim, Particle *cpart, int x, int y, int brushX, int brushY, float strength)
{
	if (!sim->aheat_enable)
	{
		return 0;
	}

	sim->hv[y / AIRCELL][x / AIRCELL] += AirAdd(strength * 2.0f);
	if (sim->hv[y / AIRCELL][x / AIRCELL] > MAX_TEMP) sim->hv[y / AIRCELL][x / AIRCELL] = MAX_TEMP;
	if (sim->hv[y / AIRCELL][x / AIRCELL] < MIN_TEMP) sim->hv[y / AIRCELL][x / AIRCELL] = MIN_TEMP;
	return 1;
}
