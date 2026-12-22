#include <stdio.h>
#include <new>
#include <condition_variable>
#include <memory>
#include <thread>

#include "MathematicaProxy.h"
#include "../Configuration.h"


namespace services
{
	const char* MathematicaStatus::identify() const
	{
		switch (value_)
		{
		case OK:					return "OK";
		case WsInitializeFailed:	return "WsInitializeFailed";
		case LinkOpenFailed:		return "LinkOpenFailed";
		case KernelConnectFailed:	return "KernelConnectFailed";
		case InvalidInput:			return "InvalidInput";
		case WstpError:				return "WstpError";
		case UnexpectedResult:		return "UnexpectedResult";
        case Timeout:       		return "Timeout";
		}
		return "Unknown";
	}


	std::unique_ptr<MathematicaProxy> MathematicaProxy::instance_;
    std::timed_mutex MathematicaProxy::timed_mutex_;
    std::mutex MathematicaProxy::mutex_;

	MathematicaStatus MathematicaProxy::init()
	{
        using namespace std::chrono;
        auto& cfg = services::Configuration::get_instance();
        const auto deadline = steady_clock::now()
                              + milliseconds(std::stoi(cfg.get(cfg.MATHEMATICA_INIT_TIMEOUT, "0")));

        std::unique_lock<std::timed_mutex> lock(timed_mutex_, deadline);
        if (!lock.owns_lock())
            return MathematicaStatus::Timeout;

        if (instance_)
            return MathematicaStatus::OK;

        struct State {
            std::mutex m;
            std::condition_variable cv;
            bool done = false;
            bool abandoned = false;
            std::unique_ptr<MathematicaProxy> proxy;
        };
        auto st = std::make_shared<State>();

        std::thread([st] {
            // No make_unique, because the constructor is private.
            std::unique_ptr<MathematicaProxy> p(new (std::nothrow) MathematicaProxy());

            std::lock_guard<std::mutex> g(st->m);
            if (st->abandoned)
                return;                      // init() hat aufgegeben: p wird hier zerstört,
            // der Destruktor räumt Link und Env auf
            st->proxy = std::move(p);
            st->done = true;
            st->cv.notify_one();
        }).detach();

        std::unique_lock<std::mutex> lk(st->m);
        if (!st->cv.wait_until(lk, deadline, [&] { return st->done; })) {
            st->abandoned = true;
            return MathematicaStatus::Timeout;
        }

        instance_ = std::move(st->proxy);
        if (!instance_)
            return MathematicaStatus::WsInitializeFailed;

        MathematicaStatus status = instance_->status_;
        if (status != MathematicaStatus::OK)
            instance_.reset();  // the destructor cleans up whatever was already opened

        return status;
	}


	MathematicaProxy* MathematicaProxy::instance()
	{
		return instance_.get();
	}


	MathematicaProxy::MathematicaProxy()
	{
		int err = 0;

		ep_ = WSInitialize((WSParametersPointer)0);
		if (ep_ == (WSENV)0) {
			status_ = MathematicaStatus::WsInitializeFailed;
			return;
		}

        lp_ = WSOpenString(ep_, (std::string(" -linkmode launch -linkname ")
                                + Configuration::get_instance().get(Configuration::get_instance().MATHEMATICA_LINKNAME,"")).c_str() , &err);
		if (lp_ == (WSLINK)0) {
			fprintf(stderr, "WSOpenString failed (WSTP error %d).\n", err);
			status_ = MathematicaStatus::LinkOpenFailed;
			return;
		}

		// Make sure the kernel has really been launched and is connected.
		if (!WSActivate(lp_)) {
			fprintf(stderr, "Could not connect to MathKernel: %s.\n", WSErrorMessage(lp_));
			status_ = MathematicaStatus::KernelConnectFailed;
			return;
		}
	}


	MathematicaProxy::~MathematicaProxy()
	{
		// Closing the link terminates the kernel that was started in "launch" mode.
		if (lp_) WSClose(lp_);
		if (ep_) WSDeinitialize(ep_);
	}


	MathematicaStatus MathematicaProxy::test_mathematica(int* integer_to_test)
	{
		int pkt, n, prime, expt;
		int len, lenp, k;

		if (integer_to_test == nullptr) // this option only makes sense if there is a console
		{
			printf("Integer to factor: ");

#if defined(_MSC_VER) && (_MSC_VER >= 1400)
			if (scanf_s("%d", &n) != 1)
#else
			if (scanf("%d", &n) != 1)
#endif
				return MathematicaStatus::InvalidInput;
		}
		else {
			n = *integer_to_test;
		}

		std::lock_guard<std::mutex> lock(mutex_);

		WSPutFunction(lp_, "EvaluatePacket", 1L);
		WSPutFunction(lp_, "FactorInteger", 1L);
		WSPutInteger(lp_, n);
		WSEndPacket(lp_);

		while ((pkt = WSNextPacket(lp_), pkt) && pkt != RETURNPKT) {
			WSNewPacket(lp_);
			if (WSError(lp_)) return fail();
		}
		 
		if (!WSTestHead(lp_, "List", &len)) return fail();
		for (k = 1; k <= len; k++) {
			if (WSTestHead(lp_, "List", &lenp)
				&& lenp == 2
				&& WSGetInteger(lp_, &prime)
				&& WSGetInteger(lp_, &expt)
				) {
				printf("%d ^ %d\n", prime, expt);
			}
			else {
				return fail();
			}
		}

		// Finish the packet so the link is ready for the next call.
		WSNewPacket(lp_);
		// we dont't test the result - if Mathematica returns a result at all, it will be correct
		return MathematicaStatus::OK;
	}


	MathematicaStatus MathematicaProxy::fail()
	{
		MathematicaStatus status = MathematicaStatus::UnexpectedResult;

		if (WSError(lp_)) {
			fprintf(stderr, "Error detected by WSTP: %s.\n", WSErrorMessage(lp_));
			status = MathematicaStatus::WstpError;
		}
		else {
			fprintf(stderr, "Error detected by this program.\n");
		}

		// Try to keep the link usable for further calls.
		WSClearError(lp_);
		WSNewPacket(lp_);

		return status;
	}
}
