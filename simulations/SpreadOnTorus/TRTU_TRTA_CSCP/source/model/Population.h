#pragma once
#include <cstddef>
#include <memory>
#include <vector>

#include "../services/Configuration.h"

namespace model
{
	class Cell;

	// the abstract base class of the single complete population and its subpopulations
	class Population
	{
	public:
		virtual ~Population() = default;

		// the cells of this population: the set itself is fixed,
		// the states of the cells can change
		virtual const std::vector<Cell*>& get_cells() const = 0;

	protected:
		Population() = default;
	};


	// subpopulations: these are collections of cells representing subsets of the complete population
	// the subsets may change over time
	class SubPopulation : public Population, protected std::vector<Cell*>
	{
	public:
		const std::vector<Cell*>& get_cells() const override { return *this; }

	protected:
		SubPopulation(const services::GroupConfiguration& group_configuration, const std::vector<Cell*>& selection);
		~SubPopulation() override;

		const services::GroupConfiguration group_configuration;
	};


	// owns the cells of the complete population. A separate base class, because
	// base classes are constructed before members: listed before SubPopulation,
	// the cells exist when SubPopulation receives their pointers ("base-from-member").
	class CellStorage
	{
	protected:
		CellStorage(int width, int height);
		~CellStorage();   // defined in the .cpp, where Cell is complete

		const std::vector<std::unique_ptr<Cell>> owned_cells;   // index = y * width + x
	};


	// the complete population: width x height cells on a torus.
	// The cells are created in the constructor and live as long as the population.
	class CompletePopulation : private CellStorage, public SubPopulation   // order matters, see CellStorage
	{
	public:
		CompletePopulation(const services::GroupConfiguration& group_configuration, int width, int height);
		~CompletePopulation() override;

		CompletePopulation(const CompletePopulation&) = delete;
		CompletePopulation& operator=(const CompletePopulation&) = delete;

		int get_width() const noexcept { return width; }
		int get_height() const noexcept { return height; }

		// cell at (x, y); coordinates wrap around (torus), so -1 is the last column/row
		Cell* cell_at(int x, int y) const noexcept;

	private:
		const int width;
		const int height;
	};
} // namespace model
