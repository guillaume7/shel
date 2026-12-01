"""
End-to-end Playwright tests for the SHEL web UI.

Requirements: pip install playwright  +  playwright install chromium
Run with: pytest tests/python/test_web_e2e.py -v --tb=short

Backend must already be running:
    PYTHONPATH=src/python uvicorn shel.web.server:app --port 8000
Frontend dev server (or built dist served by backend):
    cd src/web && npm run dev -- --port 5173
"""

from __future__ import annotations

import json
import time

import pytest
from playwright.sync_api import Page, expect, sync_playwright

UI_URL = "http://localhost:5173"
API_URL = "http://localhost:8000"

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def api_get(url: str) -> dict:
    import urllib.request

    with urllib.request.urlopen(url, timeout=5) as r:
        return json.loads(r.read())


def api_post(url: str, body: dict) -> dict:
    import urllib.request

    data = json.dumps(body).encode()
    req = urllib.request.Request(
        url, data=data, headers={"Content-Type": "application/json"}, method="POST"
    )
    with urllib.request.urlopen(req, timeout=5) as r:
        return json.loads(r.read())


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture(scope="session")
def browser_page():
    """Launch a persistent Playwright page for the entire test session."""
    with sync_playwright() as p:
        browser = p.firefox.launch(headless=True)
        page = browser.new_page()
        page.set_default_timeout(10_000)
        yield page
        browser.close()


# ---------------------------------------------------------------------------
# 1. API-level tests (pure HTTP, no browser needed)
# ---------------------------------------------------------------------------


class TestAPIEndpoints:
    def test_health(self):
        data = api_get(f"{API_URL}/api/health")
        assert data["status"] == "ok"

    def test_scenarios_list(self):
        data = api_get(f"{API_URL}/api/scenarios")
        expected = {"tc_bump", "tc_geostrophic", "tc_isla", "tc_taylor", "step"}
        assert expected == set(data.keys()), f"Missing scenarios: {expected - set(data.keys())}"
        for name, info in data.items():
            assert "display" in info
            assert "description" in info

    def test_config_get(self):
        data = api_get(f"{API_URL}/api/config")
        assert "grid" in data
        assert "model" in data
        assert data["grid"]["nx"] > 0
        assert data["grid"]["ny"] > 0
        assert data["grid"]["dx"] > 0
        assert data["grid"]["dy"] > 0

    def test_config_update_dx_dy(self):
        result = api_post(f"{API_URL}/api/config", {"dx": 2000.0, "dy": 3000.0})
        assert result["status"] == "ok"
        cfg = result["config"]
        assert cfg["grid"]["dx"] == 2000.0
        assert cfg["grid"]["dy"] == 3000.0

    def test_config_scenario_tc_bump(self):
        result = api_post(
            f"{API_URL}/api/config",
            {"ic_scenario": "tc_bump", "grid_nx": 50, "grid_ny": 50},
        )
        assert result["status"] == "ok"
        cfg = result["config"]
        assert cfg["initial_conditions"]["type"] == "gaussian_bump"
        assert cfg["bathymetry"]["type"] == "flat"
        assert cfg["grid"]["nx"] == 50  # explicit override preserved

    def test_config_scenario_tc_geostrophic(self):
        result = api_post(
            f"{API_URL}/api/config", {"ic_scenario": "tc_geostrophic"}
        )
        cfg = result["config"]
        assert cfg["model"]["coriolis_parameter"] == pytest.approx(1.0e-4)
        assert cfg["initial_conditions"]["velocity"]["type"] == "geostrophic"

    def test_config_scenario_tc_isla(self):
        result = api_post(f"{API_URL}/api/config", {"ic_scenario": "tc_isla"})
        cfg = result["config"]
        assert cfg["bathymetry"]["type"] == "island"

    def test_config_scenario_tc_taylor(self):
        result = api_post(f"{API_URL}/api/config", {"ic_scenario": "tc_taylor"})
        cfg = result["config"]
        assert cfg["bathymetry"]["type"] == "seamount"
        assert cfg["initial_conditions"]["velocity"]["type"] == "uniform"
        assert cfg["initial_conditions"]["velocity"]["make_geostrophic_level_from_u"] is True

    def test_config_scenario_step(self):
        result = api_post(f"{API_URL}/api/config", {"ic_scenario": "step"})
        cfg = result["config"]
        assert cfg["bathymetry"]["type"] == "step"

    def test_config_unknown_scenario_400(self):
        import urllib.error

        try:
            api_post(f"{API_URL}/api/config", {"ic_scenario": "nonexistent"})
            pytest.fail("Expected 400 error not raised")
        except urllib.error.HTTPError as e:
            assert e.code == 400

    def test_status_endpoint(self):
        data = api_get(f"{API_URL}/api/status")
        assert "running" in data
        assert "step" in data
        assert "time" in data
        assert data["running"] is False  # not started


# ---------------------------------------------------------------------------
# 2. Simulation lifecycle tests (API, no browser)
# ---------------------------------------------------------------------------


class TestSimulationLifecycle:
    def setup_method(self):
        """Reset solver before each test."""
        api_post(f"{API_URL}/api/control/reset", {})
        time.sleep(0.2)

    def test_reset_then_start_pause_reset(self):
        # Reset first to ensure clean state
        api_post(f"{API_URL}/api/control/reset", {})
        time.sleep(0.3)

        # Apply a small scenario with a long duration so it stays running
        api_post(
            f"{API_URL}/api/config",
            {
                "ic_scenario": "tc_bump",
                "grid_nx": 20,
                "grid_ny": 20,
                "dt": 2.0,
                "dx": 5000.0,
                "dy": 5000.0,
            },
        )
        # duration large enough that the simulation won't finish in <2s
        api_post(f"{API_URL}/api/config", {"dt": 2.0, "duration": 86400.0})  # 1 day

        # Start
        result = api_post(f"{API_URL}/api/control/start", {})
        assert result["status"] == "started"
        time.sleep(1.5)  # give the async runner time to spin up

        status = api_get(f"{API_URL}/api/status")
        assert status["running"] is True

        # Stop (pause)
        result = api_post(f"{API_URL}/api/control/stop", {})
        assert result["status"] in ("stopped", "paused")
        time.sleep(0.2)

        # Reset
        result = api_post(f"{API_URL}/api/control/reset", {})
        assert result["status"] == "reset"
        time.sleep(0.2)
        status = api_get(f"{API_URL}/api/status")
        assert status["running"] is False


# ---------------------------------------------------------------------------
# 3. Browser UI tests
# ---------------------------------------------------------------------------


class TestWebUI:
    def test_page_loads(self, browser_page: Page):
        browser_page.goto(UI_URL)
        expect(browser_page).to_have_title("SHEL - Shallow Water Model")

    def test_scenario_dropdown_present(self, browser_page: Page):
        browser_page.goto(UI_URL)
        sel = browser_page.locator("#param-scenario")
        expect(sel).to_be_visible()
        # All 5 MATLAB scenarios should be options
        for value in ["tc_bump", "tc_geostrophic", "tc_isla", "tc_taylor", "step"]:
            opt = browser_page.locator(f"#param-scenario option[value='{value}']")
            expect(opt).to_have_count(1)

    def test_dx_dy_inputs_present(self, browser_page: Page):
        browser_page.goto(UI_URL)
        expect(browser_page.locator("#param-dx")).to_be_visible()
        expect(browser_page.locator("#param-dy")).to_be_visible()

    def test_coriolis_input_present(self, browser_page: Page):
        browser_page.goto(UI_URL)
        expect(browser_page.locator("#param-coriolis")).to_be_visible()

    def test_select_tc_bump_shows_description(self, browser_page: Page):
        browser_page.goto(UI_URL)
        browser_page.wait_for_load_state("networkidle")
        browser_page.select_option("#param-scenario", value="tc_bump")
        # Description should appear
        desc = browser_page.locator("#scenario-description")
        expect(desc).not_to_be_empty()

    def test_select_tc_geostrophic_sets_coriolis(self, browser_page: Page):
        browser_page.goto(UI_URL)
        browser_page.wait_for_load_state("networkidle")
        browser_page.select_option("#param-scenario", value="tc_geostrophic")
        # Coriolis input should be updated to 1e-4
        coriolis_val = browser_page.locator("#param-coriolis").input_value()
        assert float(coriolis_val) == pytest.approx(1.0e-4)

    def test_select_tc_isla_sets_zero_coriolis(self, browser_page: Page):
        browser_page.goto(UI_URL)
        browser_page.wait_for_load_state("networkidle")
        # First set geostrophic to verify override
        browser_page.select_option("#param-scenario", value="tc_geostrophic")
        browser_page.select_option("#param-scenario", value="tc_isla")
        coriolis_val = browser_page.locator("#param-coriolis").input_value()
        assert float(coriolis_val) == pytest.approx(0.0)

    def test_control_buttons_present(self, browser_page: Page):
        browser_page.goto(UI_URL)
        expect(browser_page.locator("#btn-start")).to_be_visible()
        expect(browser_page.locator("#btn-stop")).to_be_visible()
        expect(browser_page.locator("#btn-reset")).to_be_visible()

    def test_start_stop_reset_cycle(self, browser_page: Page):
        """Test the full Start → Stop → Reset button cycle visually."""
        browser_page.goto(UI_URL)
        browser_page.wait_for_load_state("networkidle")

        # Apply a small fast scenario first via API
        api_post(f"{API_URL}/api/control/reset", {})
        api_post(
            f"{API_URL}/api/config",
            {
                "ic_scenario": "tc_bump",
                "grid_nx": 20,
                "grid_ny": 20,
                "dt": 2.0,
                "dx": 5000.0,
                "dy": 5000.0,
            },
        )
        api_post(f"{API_URL}/api/config", {"duration": 20.0, "dt": 2.0})

        # Click Start
        browser_page.click("#btn-start")
        time.sleep(1.0)

        # Stop should now be enabled
        stop_btn = browser_page.locator("#btn-stop")
        expect(stop_btn).not_to_be_disabled()

        # Click Stop
        browser_page.click("#btn-stop")
        time.sleep(0.3)

        # Reset
        browser_page.click("#btn-reset")
        time.sleep(0.3)

        # Start should be enabled again
        expect(browser_page.locator("#btn-start")).not_to_be_disabled()

    def test_diagnostics_displayed(self, browser_page: Page):
        """After a short run the diagnostic values should be non-dash."""
        browser_page.goto(UI_URL)
        browser_page.wait_for_load_state("networkidle")

        api_post(f"{API_URL}/api/control/reset", {})
        api_post(
            f"{API_URL}/api/config",
            {
                "ic_scenario": "tc_bump",
                "grid_nx": 20,
                "grid_ny": 20,
                "dt": 2.0,
                "dx": 5000.0,
                "dy": 5000.0,
            },
        )
        api_post(f"{API_URL}/api/config", {"duration": 40.0, "dt": 2.0})

        browser_page.click("#btn-start")
        # Wait for at least one diagnostic push (output_interval=10 steps)
        browser_page.wait_for_function(
            "document.getElementById('diag-energy').textContent !== '-'",
            timeout=15_000,
        )
        energy_text = browser_page.locator("#diag-energy").inner_text()
        assert energy_text != "-", "Energy diagnostic was never updated"

        # Clean up
        browser_page.click("#btn-stop")
        api_post(f"{API_URL}/api/control/reset", {})
