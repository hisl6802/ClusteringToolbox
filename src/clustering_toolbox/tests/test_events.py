from clustering_toolbox.events import EventBus


def test_subscriber_receives_data():
    bus = EventBus()
    received = []
    bus.subscribe("ping", lambda value: received.append(value))

    bus.publish("ping", value=42)

    assert received == [42]


def test_multiple_subscribers_all_called():
    bus = EventBus()
    calls = []
    bus.subscribe("ping", lambda: calls.append("a"))
    bus.subscribe("ping", lambda: calls.append("b"))

    bus.publish("ping")

    assert calls == ["a", "b"]


def test_publish_with_no_subscribers_is_harmless():
    EventBus().publish("nobody_listening", x=1)


def test_unsubscribe():
    bus = EventBus()
    calls = []
    handler = lambda: calls.append("x")
    bus.subscribe("ping", handler)
    bus.unsubscribe("ping", handler)

    bus.publish("ping")

    assert calls == []