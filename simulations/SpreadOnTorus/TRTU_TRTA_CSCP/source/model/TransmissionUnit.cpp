#include "TransmissionUnit.h"

#include <stdexcept>

#include "Cell.h"
#include "../services/Configuration.h"

namespace model
{
	TransmissionUnit::TransmissionUnit(services::TransmissionUnitConfiguration unit_configuration, std::vector<Cell*> cells)
		: std::vector<Cell*>(cells), unit_configuration(unit_configuration) {}

} // namespace model
