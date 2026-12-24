//! Canonical ecological state layout for Workflow-integrated models.

use scientific_workflow::state::StateSchemaProvider;

/// Stable provenance identity for the canonical ecological state layout.
pub const ECOLOGICAL_STATE_SCHEMA_ID: &str = "ecological-state-toolkit.ecological-state.v1";

/// Returns the toolkit's canonical ecological state-schema provider.
///
/// The JSON is embedded in this crate, making Ecological State Toolkit its sole
/// owner. This function performs no filesystem IO or parsing. A downstream
/// state-backed simulation returns the descriptor from
/// `StateSimulation::standard_state_schema`; Workflow validates and caches it
/// during Study preflight.
/// Use the same Workflow 0.20 dependency in the receiving model.
pub const fn ecological_state_schema() -> StateSchemaProvider {
    StateSchemaProvider::new(
        ECOLOGICAL_STATE_SCHEMA_ID,
        include_bytes!("../schemas/ecological_state.json"),
    )
}
