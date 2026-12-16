module.exports = [
  { "type": "heading", "defaultValue": "Cellface" },
  { "type": "text", "defaultValue": "Human fibroblasts in brightfield write the time. Optionally stain them. Cells divide about once a day; tap the watch to shuffle them, double-tap to passage the culture back to 34 cells." },
  {
    "type": "section",
    "items": [
      { "type": "heading", "defaultValue": "Nuclei" },
      { "type": "toggle", "messageKey": "NucOn", "label": "Stain nuclei (e.g. DAPI)", "defaultValue": false },
      { "type": "color", "messageKey": "NucColor", "label": "Colour", "defaultValue": "0055FF", "sunlight": false }
    ]
  },
  {
    "type": "section",
    "items": [
      { "type": "heading", "defaultValue": "Cell body" },
      { "type": "toggle", "messageKey": "BodyOn", "label": "Stain cell body (e.g. GFP)", "defaultValue": false },
      { "type": "color", "messageKey": "BodyColor", "label": "Colour", "defaultValue": "55FF55", "sunlight": false }
    ]
  },
  {
    "type": "section",
    "items": [
      { "type": "heading", "defaultValue": "Mitochondria" },
      { "type": "toggle", "messageKey": "MitoOn", "label": "Stain mitochondria (e.g. MitoTracker)", "defaultValue": false },
      { "type": "color", "messageKey": "MitoColor", "label": "Colour", "defaultValue": "FF0000", "sunlight": false }
    ]
  },
  { "type": "submit", "defaultValue": "Save" }
];
